# Audit of out-of-date statements, part b (2026-12-11)

**Scope.** One audit agent, for the realization supervisor. Folders: `moderate`, `one_more`, `parallel`, `prompts`, `quadratic`, `rkn`, `superlinear` under `realization/`. Not covered: `one_more/order14_24_finish/src/`. Report only.

**Sources.** In order of authority: `README.md`, `stage_bounds.md`, FINDINGS 1-173, `FUTURE_TASKS.md` (2026-12-11), git log. Where those are silent, CLAUDE.md and `SUPERVISOR_STATE.md` are cited as supporting sources.

**Categories.**
- **S**: status line no longer true.
- **B**: bound or stage count superseded.
- **C**: claim corrected or refuted.
- **F**: duplicate or scratch file, or external copy.
- **P**: plan for a task that was settled or abandoned.
- **N**: number disagrees with the current tables.
- **U**: "unchecked" or "not certified" remark no longer true.

"U-file" means the file is not committed.

### Summary

62 items: S 20, B 18, P 10, C 5, F 3, N 3, U 3.

- **Most serious:** O1, O2/O3, O6, O12, O16/O17, O19-O27, M1-M5, R1/R3/R4, Q1/Q3.
- **Found nothing stale:**
  - `prompts/`: the round-4 status table, dated 2026-12-11, agrees with FUTURE_TASKS.
  - `rkn/`: still nothing computed.
  - `one_more/order16_29`, `order16_29b`, `order17_32` (except O28), `order18_35`, `order18_35b`, `order19_39`, `pattern`, `order12*`.
  - `superlinear/general`, `superlinear/LEADS.md` (it has an "Answered" line at the top).
  - `quadratic/construct/ORDINARY.md`, `moderate/cert15`.
  - `one_more/order14_24_finish/NOTES.md` is current, but it has no date line. Suggest adding "2026-12-10".

### one_more/

- **O1** `order14_nonlinear/NOTES.md:3` (U-file)
  - Stale: "No method was found, and nothing here proves that none exists."
  - Current: 25-stage order-14 methods exist, with existence proved (FINDINGS 74, 80; `order14_nonlinear2/`).
  - Category: S.
  - Fix: add "Superseded by ../order14_nonlinear2/ (FINDINGS 74, 2026-12-08)."
- **O2** `order14_proof/` to `order14_proof12/NOTES.md`, line 3 of each (12 U-files)
  - Stale: "Nonexistence is not proved", "Work in progress", with status tables in Section 0.
  - Current: this route was stopped. The prompt of 2026-12-09 (`prompts/chatgpt_2026-12-09_order14_24.md:6`) says its author "judged that route unlikely to finish". The current state is the FUTURE_TASKS High item "Order 14 with 24 stages": `cgpt/order14-24/`, `order14_24_branches/`, `order14_24_finish/`, and the round-4 prompt.
  - Category: P.
  - Fix: one dated line in each: "Route stopped 2026-12-08; superseded by cgpt/order14-24 and one_more/order14_24_*; see FUTURE_TASKS." `order14_proof12` Section 0 is the final status table of this route.
- **O3** Lines in the same files saying jobs are running:
  - `order14_proof3/NOTES.md:99-101`, `order14_proof5:153`, `order14_proof6:3` and `:104-117`, `order14_proof8:58`, `order14_proof9:3`, `order14_proof10:3`, `order14_proof11:106`, `order14_proof12:113`.
  - Stale: "jobs are still running", "Jobs are running (Section 7)".
  - Current: same as O2. No later results of these jobs are recorded.
  - Category: S.
  - Fix: covered by the O2 line. Optionally change these to "were running on 2026-12-08".
- **O4** `order14/NOTES.md:3` (U-file)
  - Stale: "The question is still open." Not checked by anyone else.
  - Current: the question is still open (FUTURE_TASKS), but this approach was replaced by O2 and then by the `order14_24_*` work.
  - Category: P.
  - Fix: add a pointer to FUTURE_TASKS.
- **O5** `order14_idea/NOTES.md:3`
  - Stale: "The branch X3 is not closed."
  - Current: superseded as in O4.
  - Category: P.
  - Fix: same pointer.
- **O6** `order14_24_branches/NOTES.md:21-23, 136, 305-318` (U-file)
  - Stale: "the exact run was still going"; "Jobs left running: b1_exact_chain.sh, PID 1786170 … b1_homog_Ip.sing, PID 1628761".
  - Current:
    - Branch-1 completeness is still [M], and std(G) over Q is running (FUTURE_TASKS, 2026-12-11).
    - Singular's verifyGB crashed (CLAUDE.md, 2026-12-10).
    - `SUPERVISOR_STATE.md:11-27`: the 600-prime chain failed and was rerun with 1200 primes; `b1_homog_Ip` stopped at its 25 GB cap; verifyGB crashed three times; now `b1_gb_verify3.sing`.
  - Category: S.
  - Fix: a dated note at the end of the Summary and under "Jobs left running".
- **O7** `order13_nonlinear/NOTES.md:3`
  - Stale: "There is no certificate yet that an exact method exists, and nothing here was checked independently." This contradicts the supervisor's line 6.
  - Current: existence proved and checked (FINDINGS 71; `checks/order13_nonlinear/CHECK.md`).
  - Category: S.
  - Fix: correct the status line.
- **O8** `order13_14_opt/tmp/n13/NOTES.md` (U-file)
  - Stale: an exact copy of `order13_nonlinear/NOTES.md` (checked with diff), including the stale line from O7.
  - Current: `order13_14_opt/NOTES.md:92` says `tmp/` is scratch and not to be committed.
  - Category: F.
  - Fix: delete it, or leave it uncommitted.
- **O9** `order14_nonlinear2/NOTES.md:3`
  - Stale: "no certificate yet … nothing here was checked."
  - Current: existence proved (FINDINGS 74; `checks/order14_nonlinear/CHECK.md`). Line 4 already says so.
  - Category: S.
  - Fix: correct line 3.
- **O10** `order13_14_opt/NOTES.md:3`
  - Stale: "Nothing here was checked by others."
  - Current: all 53,272 conditions were verified by the supervisor's program (FINDINGS 80).
  - Category: U.
  - Fix: add "order conditions rechecked by the supervisor (FINDINGS 80)".
- **O11** `order13_14_opt/NOTES.md:3` ("stopped for a successor") and `:83-88` ("Next steps": finer scans, F2 certificate, order 13)
  - Current: the user decided on 2026-12-08 that the project does no searches for smaller error constants; only stage counts matter (memory note "stage-bounds-not-error-constants"). FUTURE_TASKS lists nothing here.
  - Category: P.
  - Fix: "Not continued (user's decision, 2026-12-08: stage counts only)."
- **O12** `order15/NOTES.md:3, 6, 198`
  - Stale: "Not checked by anyone else"; "the minimum would be 27 or 28"; "27 or 28 once the 28-stage method is certified".
  - Current: existence of a 28-stage method with real algebraic coefficients is proved and checked (FINDINGS 82; `checks/order15_28/`).
  - Category: S.
  - Fix: a dated line at the top: "28-stage existence proved, FINDINGS 82."
- **O13** `order15/NOTES.md:195-198` (Section 9f)
  - Stale: "No search and no computation modulo primes was made for 27."
  - Current: `order15_27`, `order15_27b`, `order15_27c` do this. Still open (FUTURE_TASKS).
  - Category: P.
  - Fix: add pointers.
- **O14** `order15/NOTES.md:205`
  - Stale: "Order 16 (stated by D. K. Zhang: 34; lower bound 29) [C, not started]".
  - Current: lower bound 30 (FINDINGS 151); a 31-stage method exists (FINDINGS 95, 137).
  - Category: B.
  - Fix: add "(now 30 to 31)".
- **O15** `order15/tmp/sec9.md`, `sec9d.md`, `sec9g.md` (U-files)
  - Stale: drafts of `NOTES.md` Section 9, which is now in the note. `sec9g:5` repeats O14.
  - Category: F.
  - Fix: delete them, or leave them uncommitted.
- **O16** `order15_27b/NOTES.md:10`, item 3 (U-file)
  - Stale: "The pairs that exist modulo 31, 37 and 41 … look like real 27-stage tableaux … a proof must contain integers divisible by 31, 37 and 41."
  - Current: `order15_27c/NOTES.md`, Section 0:
    - Item 3: the pairs at 37, 41 and 83, and the second pair at 31, contain ends that cannot be realized; they are artifacts of the superset.
    - Item 2: none of the 32 tableaux modulo 31 lifts modulo 31^2.
    - 27c itself is unchecked (FUTURE_TASKS).
  - Category: C.
  - Fix: "Corrected by ../order15_27c (2026-12-09), items 2-3."
- **O17** `order15_27/NOTES.md:11-13` (U-file)
  - Stale: "Pairs that fit exist only for q = 31, 37, 41."
  - Current: same correction as O16.
  - Category: C.
  - Fix: same note.
- **O18** `order15_27/NOTES.md:159-163` ("Next step")
  - Current: replaced by 27b ("recommendation is not to continue with the full list of eliminations") and by 27c. FUTURE_TASKS: decide between an exclusion proof and a search for real tableaux.
  - Category: P.
  - Fix: add a pointer.
- **O19** `order16/NOTES.md:6`
  - Stale: "31 stages: no method for all trees was found."
  - Current: FINDINGS 95, 137 (`order16_31/`).
  - Category: S.
  - Fix: "Superseded by ../order16_31 (FINDINGS 95, 137)."
- **O20** `order16/NOTES.md:11`
  - Stale: "lower bound 29".
  - Current: 30 (FINDINGS 151).
  - Category: B.
- **O21** `order16_31/NOTES.md:7`
  - Stale: "It is not certified: that an exact method exists nearby is not proved."
  - Current: existence proved (FINDINGS 137; `checks/orders16_21_exact/`).
  - Category: S.
  - Fix: correct the line.
- **O22** `order16_31/NOTES.md:6`
  - Stale: "lower bound 29".
  - Current: 30 (FINDINGS 151).
  - Category: B.
- **O23** `order16_30/NOTES.md:6` and `order16_30b/NOTES.md:6` (U-files)
  - Stale: "The bounds stay: 31 stages known, lower bound 29" (and the same in 30b).
  - Current: lower bound 30 (FINDINGS 151), so 30 stages is the remaining gap (FUTURE_TASKS).
  - Category: B. Counted as 2 items.
  - Fix: a dated line in each.
- **O24** `order17/NOTES.md:4-5` (U-file)
  - Stale: "Status: no method for all trees with fewer than 37 stages … lower bound 32".
  - Current: 35 stages, existence proved (FINDINGS 132, 145); lower bound 33 (FINDINGS 166).
  - Category: S.
  - Fix: "Superseded by ../order17b, ../order17c."
- **O25** `order17b/NOTES.md:7`
  - Stale: "known before: 37; lower bound 32".
  - Current: 35 (`order17c`, FINDINGS 132); lower bound 33 (FINDINGS 166).
  - Category: B.
- **O26** `order17c/NOTES.md:4`
  - Stale: "that exact methods exist nearby was not proved."
  - Current: FINDINGS 145 (`checks/order17_exact/`).
  - Category: S.
- **O27** `order17c/NOTES.md:6` and `:83`
  - Stale: "lower bound 32"; "30 stages at order 16 (known: 31; lower bound 29)".
  - Current: 33 (FINDINGS 166) and 30 (FINDINGS 151).
  - Category: B.
- **O28** `order17_32/NOTES.md:7`
  - Stale: "best known method: 35, numerical".
  - Current: existence proved (FINDINGS 145, dated 2026-12-08).
  - Category: N.
  - Fix: "35, existence proved".
- **O29** `order18_34/REDUCTION.md:3` (U-file)
  - Stale: "Nonexistence is NOT proved; the lower bound at order 18 stays 34."
  - Current: 35 (FINDINGS 153), then 36 (FINDINGS 164; `order18_35`, `order18_35b`).
  - Category: B.
  - Fix: "Superseded by FINDINGS 153, 164."
- **O30** `LEADS.md:14-16`
  - Stale: "smallest known" 20, 23, 26 (Zhang, stated) at orders 12, 13, 14.
  - Current: 19, 22, 25 (FINDINGS 67, 71, 74; README).
  - Category: N.
  - Fix: a dated note under the table.
- **O31** `LEADS.md:29`
  - Stale: "Order 14 with 24 stages … Work in `order14/`."
  - Current: as in O2.
  - Category: P.
  - Fix: add a pointer to FUTURE_TASKS.

### moderate/

- **M1** `explicit12/NOTES.md:3`
  - Stale: "Orders 28 with 88 and 31 with 107 are open."
  - Current: both found (FINDINGS 156, 162; `explicit13`).
  - Category: S.
  - Fix: "Found later: FINDINGS 156, 162."
- **M2** `explicit13/NOTES.md:3`
  - Stale: "Searches with corrected equations are running."
  - Current: 107 at order 31 was found (FINDINGS 162). The work continued in `explicit32` (2026-12-09/10).
  - Category: S.
- **M3** `explicit14/NOTES.md:1, 3` (U-folder)
  - Stale: "searches running"; "State (2026-12-09, about 01:00): nothing found yet"; a "To commit" list.
  - Current: no result recorded. README still gives 100 at order 30 and 107 at order 31, not 99 or 106.
  - Category: S.
  - Fix: record the outcome or "stopped"; decide whether to commit.
- **M4** `explicit20to22/NOTES.md:3, 85`
  - Stale: "Work in progress … no existence proofs"; "No method of order 20 with 47 stages has been built yet."
  - Current: built (FINDINGS 127, `explicit20b`). Existence of the 47, 52 and 56 stage methods proved (FINDINGS 146, 138, 141).
  - Category: S.
- **M5** `explicit20b/NOTES.md:3`
  - Stale: "Numerical, no existence proofs."
  - Current: FINDINGS 146 (`checks/orders20_23_exact/`).
  - Category: S.
- **M6** `explicit17to21/NOTES.md:3`
  - Stale: "no existence proofs".
  - Current: the 40 and 44 stage methods have real algebraic counterparts (FINDINGS 122); the counts are superseded by 39 and 43 (FINDINGS 142, 144, 148, 149).
  - Category: S.
- **M7** `explicit18two/NOTES.md:7`
  - Stale: "lower bound 34".
  - Current: 36 (FINDINGS 164).
  - Category: B.
- **M8** `explicit19two/NOTES.md:7`
  - Stale: "lower bound 37".
  - Current: 39 (FINDINGS 153; README).
  - Category: B.
- **M9** "Work in progress" and "Still running from E7: Q32a, Q32b, g14e"
  - Where: `explicit5:3`, `explicit6:3`, `explicit9:3` and `:76`, `explicit10:3` and `:52`, `explicit11:82`; also `explicit7:57` ("build and tests are running").
  - Current: the series ended in `explicit32` (2026-12-10). FUTURE_TASKS lists no such searches.
  - Category: S.
  - Fix: optional dated note; low priority.
- **M10** `explicit32/NOTES.md:58, 79-95`
  - Stale: "Order 33 … (in progress)"; "Jobs left running (… 04:00 on 2026-12-10)"; "Next steps" for orders 32 and 33.
  - Current: FUTURE_TASKS (2026-12-11) lists no search for 113/114 stages or order 33, only exact methods at orders 28-32 (Medium).
  - Category: S. The supervisor should verify that the jobs ended.
- **M11** Titles and results of `explicit2` to `explicit11`
  - Stale: for example, 30/37/41/45/49 stages at orders 15/17-20 in `explicit2`.
  - Current: these are dated intermediate counts, superseded by the README table.
  - Category: N. Low priority.
  - Fix: optional one-line pointer to README.
- **M12** `dirk/NOTES.md:3, 9-10`
  - Stale: "one improved count (order 19)": 37 stages; "41 stages at order 20 … not built".
  - Current: DIRK order 19 has 36 (FINDINGS 104); order 20 has 39 (FINDINGS 125; README DIRK table).
  - Category: B.
  - Fix: "Superseded by FINDINGS 104, 125."
- **M13** `dirk/NOTES.md:68-74` ("Next steps": order 20 with 41, certify order 19)
  - Current: as in M12, and done in `dirk2`.
  - Category: P.
- **M14** `dirk2/NOTES.md:10`
  - Stale: "Order 20 with 41 stages".
  - Current: 40, then 39 (FINDINGS 111, 125).
  - Category: B.
- **M15** `dirk/tmp/zh/*` (14 files), `dirk2/tmp/zh/*` (2), `explicit/tmp/zhang/*` (6) (all U-files)
  - What they are: copies of D. K. Zhang's AI-generated notes (revision d78e242d). They speak of "current" bounds in his archive at that time, for example `explicit/tmp/zhang/rational.md`: "the current rational upper bound".
  - Category: F.
  - Fix: keep them uncommitted or delete them; they are not statements of this project.

### parallel/

- **R1** `README.md:3`
  - Stale: "Nothing is computed here yet."
  - Current: `NOTES.md` and FINDINGS 169: P(7) = P(8) = 2 (numerical), 16 tableaux in `methods/`.
  - Category: S.
  - Fix: "Results: NOTES.md, FINDINGS 169 (2026-12-09)."
- **R2** `NOTES.md:28, 33, 117-118`
  - Stale: "still running at hand-back"; "TBD sections are filled in below as the runs finish"; "sections 1 and 3 for p = 8, 9 are incomplete; searches were still running". Section 3 has no part for p = 8 or 9.
  - Current: no later results recorded. S_dep(8) and P(9) are open (FUTURE_TASKS Medium).
  - Category: S.
  - Fix: a dated line saying the runs ended without new results.
- **R3** `PREFIX_LEMMA.md:3`
  - Stale: "not checked by anyone else yet."
  - Current: checked in `checks/parallel_a/CHECK.md`, Section 2 (Lemma 1 correct; the reason in (e) was corrected, and the correction is already in the file at :117).
  - Category: U.
  - Note: the file is still uncommitted, as `NOTES.md:3` says.
- **R4** `DEPTH_OF_CONSTRUCTION.md:5`
  - Stale: "Not checked by anyone else yet."
  - Current: checked in `checks/parallel_a/CHECK.md`, Section 3 (correct).
  - Category: U.
- **R5** `LITERATURE.md:201-203`
  - Stale: "Natural next questions: (a) is P(7) = 2 … (b) is P(8) = 2?"
  - Current: answered numerically (FINDINGS 169).
  - Category: P.
  - Fix: add "(answered numerically, FINDINGS 169)".
- **Not stale:** `README.md:12-13`. P >= 2, 3, 4 from orders 5, 18 and 61 still follows from `figures/lower_bounds.txt`, recomputed by reading the file.

### superlinear/

- **L1** `step_two/NOTES.md:12-18`
  - Stale: the stage-bounds table ("now": 70 … 94 at orders 32-40, 326 at order 100) and "For 12 <= p <= 31 nothing changes (5q-11 …)".
  - Current: `figures/lower_bounds.txt` (FINDINGS 153, 160, 161, 163, 173): 78 at order 32, 106 at order 40, 349 at order 100.
  - Category: B.
  - Fix: "Current bounds: figures/lower_bounds.txt."
- **L2** `step_two/NOTES.md:21`
  - Stale: "Not settled: … whether Theorem A holds for smaller k."
  - Current: d_(k+2) >= d_k + 5 holds for k >= 9 (`growth10` Theorem 1, FINDINGS 160) and for k = 8 (`growth12` Theorem 2, FINDINGS 163).
  - Category: C.
- **L3** `step_two/NOTES.md:107`
  - Stale: N(2,4) = 23, N(3,2) = 25.
  - Current: with more checked rules, N(2,4) = 18, N(3,3) = 28, N(3,2) = 21, N(4,2) = 36 (FINDINGS 173).
  - Category: B.
- **L4** `PROOF.md:75`
  - Stale: "methods with about 1.886 p^{3/2} stages".
  - Current: (2/3)p^{3/2} (FINDINGS 53, 55).
  - Category: B.
- **L5** `PROOF.md:16-24`
  - Stale: the table and "The first improvements are at p = 62 and 63."
  - Current: this is correct relative to 5q-11, but the current bounds are larger (`figures/lower_bounds.txt`).
  - Category: B. Low priority; add a pointer.

### quadratic/

- **Q1** `LEADS.md:3`
  - Stale: "The constant is open, and so is the rate for nonlinear problems."
  - Current: the nonlinear rate is p^{3/2} (FINDINGS 54, 55). The constant is still open (FUTURE_TASKS High: 0.236 vs 0.667).
  - Category: C.
- **Q2** `LEADS.md:10`
  - Stale: the upper bounds are only Euler extrapolation and He-Huang.
  - Current: (2/3)p^{3/2} (FINDINGS 53, 55).
  - Category: B.
- **Q3** `lower/NOTES.md:24`
  - Stale: "A proof of quadratic growth for nonlinear problems must use branching trees."
  - Current: the growth for nonlinear problems is p^{3/2} (FINDINGS 54, 55).
  - Category: C.
- **Q4** `lower/NOTES.md:113`
  - Stale: the constant is "0.236 and 1.886 for S(p) … 1.886 can probably be lowered [C]".
  - Current: it was lowered to 2/3 (FINDINGS 53; `construct/NOTES.md`).
  - Category: B.
- **Q5** `construct/NOTES.md:118`
  - Stale: "What might survive [C]: joining two systems admissible for all trees".
  - Current: done (FINDINGS 55; `realization/nonlinear/PROOF.md`).
  - Category: P.

### Observations outside these folders (for the supervisor)

- `FUTURE_TASKS.md`, Medium item: "DIRK: order 19 with 37 stages (FINDINGS 59; `realization/moderate/dirk/methods/order19_37.txt` …)". The README DIRK table and FINDINGS 104 give 36 stages, so the exact-method target should probably be the 36-stage method.
- `stage_bounds.md:6` says "last updated 2026-12-08", but the file cites items from 2026-12-09 and 2026-12-10 (for example FINDINGS 166 and 170).

(Saved by the supervisor from the agent's final message; the agent could not write files.)
