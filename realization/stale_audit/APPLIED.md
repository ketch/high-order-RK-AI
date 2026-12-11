# Fixes applied from REPORT_a.md and REPORT_b.md (2026-12-11)

One documentation agent, for the realization supervisor. Each item was checked against its cited source (FINDINGS item,
file, commit, FUTURE_TASKS.md, SUPERVISOR_STATE.md) before editing. Fixes are dated notes ("**Update 2026-12-11:**",
"Note 2026-12-11") or, where a status line was plainly false, an in-place correction that keeps the original statement
("... when this was written (corrected 2026-12-11: ...)"). No historical text, result, proof or table was rewritten; no
file was deleted; no git command that changes anything was run. Line numbers are those after all edits. Paths are
relative to `realization/` unless they start with the project root file name.

Summary: 140 items (78 + 62). Applied 129 (7 of them with a wording that differs from the report's suggestion, marked
"modified" below). Not applied 11: 7 PLAN.md items by the supervisor's instruction, D19 (already stated in the file),
and the 3 F items (listed for the supervisor at the end).

Also changed, as asked: `stage_bounds.md:6` "last updated 2026-12-08" -> "last updated 2026-12-10 (the latest item
cited is FINDINGS 173; date corrected 2026-12-11)"; the file cites FINDINGS 170 (2026-12-10) and 173 (2026-12-10).

## Report a

### PLAN.md, TEAM_RULES.md
- P1: applied, `PLAN.md:5`: dated note "this file is a record of the plan and its results up to 2026-12-08; later
  results are in FINDINGS 150-173. Current bounds: `../stage_bounds.md`; open tasks: `../FUTURE_TASKS.md`."
- P2, P3, P4, P5, P7, P9, P10: not applied (supervisor's instruction: PLAN.md gets only P1, P6, P8). Sources verified;
  the P1 note points to the current bounds and tasks.
- P6: applied, `PLAN.md:99`: "(25 to 27; update 2026-12-11: 25 or 26, FINDINGS 81)".
- P8: applied, `PLAN.md:101`: "Open: order 16 with 33 stages (update 2026-12-11: 31 stages, existence proved,
  FINDINGS 95, 137; lower bound 30, FINDINGS 151)."
- T1: applied in place, `TEAM_RULES.md:13-15`: "The team's cores are assigned by the supervisor in each task (corrected
  2026-12-11: the text of 2026-12-07 said "physical cores 48-63 only"; since 2026-12-09 the user allows all 64 physical
  cores, and the machine's total load must stay at or below about 64 processes, project CLAUDE.md 2026-12-10)."
  Sources: SUPERVISOR_STATE.md:14 and :113, project CLAUDE.md.

### cat10_theory, connections
- C1: applied, `cat10_theory/CONSTRAINTS.md:7` (search stopped at the user's request, PLAN.md Phase 1; Theorem 1
  checked, FINDINGS 41).
- X1-X6: applied as one note, `connections/NOTES.md:16`, items (a)-(e): effective-order searches done (FINDINGS 171,
  172); parallel papers read and P(7) = P(8) = 2 numerically (FINDINGS 169; checks/literature_a/CHECK.md); RKN work
  started in `../rkn/`; order10_short checked (checks/order10_short/CHECK_ORDER10_SHORT.md, FINDINGS 41); papers 1-5 of
  Section 9 read 2026-12-09 (the three LITERATURE.md files). X5 modified: added as a note, not as a replacement of the
  parenthetical, which says who had checked at that time and remains true.

### dirk
- D1, D2, D3: applied, `dirk/LEADS.md:6` (lead 2: FINDINGS 58; leads 3, 7: FINDINGS 57; questions 1-3: FINDINGS 57,
  58, 70, 75, 157, 165; footnote (*): FINDINGS 59; our explicit methods 25, 31, 47: FINDINGS 74, 137, 146).
- D4, D5: applied, `dirk/lower/NOTES.md:6` ([O] p = 14, 15 answered: FINDINGS 70, 75; Thm 11 improved from order 26:
  FINDINGS 157, 165, `../lower3/dirk_bounds.txt`).
- D6, D7: applied, `dirk/lower2/NOTES.md:6` (superseded by lower3, FINDINGS 165).
- D8: applied, `dirk/order14/NOTES.md:7` (answered: 20, FINDINGS 70).
- D9: applied in place, `dirk/order15/NOTES.md:3`: "there was no existence certificate when this was written
  (corrected 2026-12-11: checked, and existence proved, in `../../checks/dirk_order15/CHECK.md` ...; FINDINGS 75)".
- D10: applied, `dirk/order16/NOTES.md:6` (26 stages found, FINDINGS 79; existence, checks/dirk_order16, FINDINGS 81).
- D11: applied in place, `dirk/order16b/NOTES.md:3` (checks/dirk_order16/CHECK.md, FINDINGS 81).
- D12: applied in place, `dirk/order17/NOTES.md:3` (checks/dirk_order17/CHECK.md, FINDINGS 93).
- D13: applied, `dirk/order18/NOTES.md:6` (order18b, FINDINGS 94; order18b/NOTES.md "Credit").
- D14: applied, `dirk/order20/NOTES.md:5` (39 stages, FINDINGS 125).
- D15: applied, `dirk/order20c/NOTES.md:5` (order 21: FINDINGS 130, 135).
- D16: applied, `dirk/order21/NOTES.md:5` (43 stages, FINDINGS 135).
- D17: applied, `dirk/order21b/NOTES.md:5` (47 stages at order 22, FINDINGS 139).
- D18: applied, `dirk/order22/NOTES.md:5` (FINDINGS 139).
- D19: not applied: line 3 of `dirk/upper/NOTES.md` already states the better bound p^2/8 + 15p/8 of the check, and
  17p/8 is still a correct (weaker) bound.
- D20: applied, `dirk/upper/NOTES.md:186` (counts of this construction; best DIRK methods 20, 23, 26, 29, 32, 36, 39 at
  orders 14-20, README; FINDINGS 70, 75, 79, 88, 94, 104, 125).
- D21: applied, a line "(Note 2026-12-11: this folder was committed on 2026-12-08, commit X.)" after each "To commit"
  line: `dirk/order14/NOTES.md:122` (3c5ddf5), `dirk/order14_nonlinear/NOTES.md:105` (3258451),
  `dirk/order15/NOTES.md:85` (3dce18e), `dirk/order16/NOTES.md:94` (1ad4dfe), `dirk/order16b/NOTES.md:157` (6cbb9b2),
  `dirk/order17/NOTES.md:94` (486b764), `dirk/order18/NOTES.md:116` (9b33aae). Commits are those that added each
  NOTES.md (git log).

### effective_order
- E1: applied in place, `effective_order/README.md:3` (checked twice, checks/effective_order_a, _b; FINDINGS 171).
- E2: applied, `effective_order/README.md:30` (added `subgroup_BD/` and `lower7/` to the file list).
- E3: applied in place, `effective_order/NOTES.md:3` (FINDINGS 171, commit 6b25f8d).
- E4: applied, modified, `effective_order/NOTES.md:5`, item (a). Workstation check (read-only): the runs had NOT ended;
  at 04:50 on 2026-12-11 (workstation time) 31 of the 34 jobs in `live_jobs.txt` were alive. (10,13), (10,14): about
  940-1,190 starts per job, none converged (no "ok 1" line; `.sol` files empty). So the report's suggested text
  "(ended; no result recorded)" would have been wrong; the note records the actual state.
- E5: applied, `effective_order/NOTES.md:5`, item (c), and E8 below.
- E6: applied, `effective_order/NOTES.md:5`, item (b) (refinement continued on the workstation; files not checked).
- E7: applied in place, `effective_order/subgroup_BD/NOTES.md:3` (checks/subgroup_BD_a, _b; FINDINGS 172, 9cbd084).
- E8: applied, `effective_order/lower7/NOTES.md:5` (FUTURE_TASKS.md rerun table; SUPERVISOR_STATE.md; workstation
  logs of `rk_eff7`: all four msolve runs ended, `elim_s7_p7.ms` with exit status 143 after 2353 s, no output).
- E9: applied, `effective_order/LITERATURE.md:102` ("yes, numerically, S_eff(6) = 6; FINDINGS 171").

### growth series
- G1: applied, `growth/PROOF.md:7` (30, 33, 36, 39, 42 at orders 16-20: FINDINGS 151, 166, 164, 153, 163).
- G2: applied in place, `growth9/NOTES.md:7`: "**Status at the time of writing, superseded by the supervisor's line
  above (note added 2026-12-11; FINDINGS 153): ...".
- G3, G4, G5: applied, `growth10/NOTES.md:5` (FINDINGS 163, 161, 173; growth12 Theorem 1; growth11 Status).
- G6, G7: applied, `growth11/NOTES.md:5` (143, 349: FINDINGS 173; d_10 >= 17: FINDINGS 163).
- G8: applied, `growth12/NOTES.md:5` (FINDINGS 173).
- G9: applied in place, `growth13/NOTES.md:3` (checks/growth13_a, _b; commit 856a901; FINDINGS 173).
- G10: applied, modified, `growth13/NOTES.md:5`: a note that FUTURE_TASKS.md now notes the count, instead of dropping
  the clause.
- G11: applied, `growth13/NOTES.md:5` (pointer to `../growth14/`, H1 unchecked; FUTURE_TASKS Medium).

### linear
- L1: applied in place, `linear/README.md:20`: "agent finished 2026-12-09 ...; corrected 2026-12-11, the line said
  "agent running": ..." (SUPERVISOR_STATE.md:168 "finished 2026-12-09, about 12:40"; FUTURE_TASKS High).
- L2, L3: applied, modified (L3 as a note, not in the table), `linear/README.md:22` (order14_24_branches,
  order14_24_finish, round-4 prompt; FINDINGS 150, 173).

### nonlinear
- N1, N2: applied, `nonlinear/COMPARISON.md:7` (42, 106, 349: FINDINGS 163, 161, 173; build/: FINDINGS 55, 56).
- N3: applied, `nonlinear/LEADS.md:5` (FINDINGS 55; build/NOTES.md Results and Section 7).
- N4: applied, `nonlinear/build/NOTES.md:5` (counts of this construction; README).

### nonneg
- NN1, NN2: applied, `nonneg/order6/NOTES.md:5` (FINDINGS 73, order6b, checks/nonneg_order6b).
- NN3: applied, `nonneg/structure/NOTES.md:5` (FINDINGS 69, 73).
- NN4: applied, `nonneg/construct/NOTES.md:148` ("(Update 2026-12-11: proved, FINDINGS 73, `../order6b/`.)").
- NN5: applied, `nonneg/LEADS.md:34` (structure/NOTES.md Proposition 5; FINDINGS 61).

### order8 to order13
- O1: applied in place, `order11/NOTES.md:3` (checks/order11/CHECK_ORDER11.md, FINDINGS 42).
- O2: applied in place, `order11/SHARED.md:3` (same check).
- O3: applied in place, `order8/SHARED.md:3` (checks/order8/CHECK_ORDER8.md, FINDINGS 39).
- O4: applied in place, `order9/SHARED.md:3` (checks/order9/CHECK_ORDER9.md, which names SHARED.md; FINDINGS 40).
- O5: applied, `order12/README.md:39` (FINDINGS 49, 74, 63, 67, 50).
- O6: applied, modified, `order11/PROOF.md:132`. The report says ceil(3p/2) is "sharp at 12 (F63, F67) and 13 (F60,
  F71)"; this is not what those items show: ceil(3p/2) = 18 and 20, while the minima are 19 and 22. The note states the
  known minima (FINDINGS 46, 63; 49, 60) and that the bound is not attained there.
- O7: applied, `order12/NOTES.md:5` (FINDINGS 46).

## Report b

### one_more
- O1: applied, `one_more/order14_nonlinear/NOTES.md:5` (FINDINGS 74, 80).
- O2, O3: applied as one note at line 5 of each of `one_more/order14_proof/NOTES.md` and `order14_proof2` to
  `order14_proof12` (12 files): route not continued; `prompts/chatgpt_2026-12-09_order14_24.md` line 6; current work;
  "Jobs described below as running are the state of 2026-12-08; their later results are not recorded here."
- O4: applied, `one_more/order14/NOTES.md:5`. O5: applied, `one_more/order14_idea/NOTES.md:5`.
- O6: applied, `one_more/order14_24_branches/NOTES.md:25` (Summary) and `:310` (Jobs left running), from
  SUPERVISOR_STATE.md (lines 11-27) and FUTURE_TASKS.md (High).
- O7: applied in place, `one_more/order13_nonlinear/NOTES.md:3` (checks/order13_nonlinear/CHECK.md, FINDINGS 71).
- O8: F item, not applied (see the list below).
- O9: applied in place, `one_more/order14_nonlinear2/NOTES.md:3` (checks/order14_nonlinear/CHECK.md, FINDINGS 74).
- O10, O11: applied in place (appended parentheticals), `one_more/order13_14_opt/NOTES.md:3` (FINDINGS 80; user's
  decision of 2026-12-08, stage counts only).
- O12, O13, O14: applied, `one_more/order15/NOTES.md:5` (FINDINGS 82, checks/order15_28; order15_27*; FINDINGS 151,
  95, 137).
- O15: F item, not applied.
- O16: applied, `one_more/order15_27b/NOTES.md:7` (order15_27c/NOTES.md Section 0, items 2-3).
- O17, O18: applied, `one_more/order15_27/NOTES.md:7`.
- O19, O20: applied, `one_more/order16/NOTES.md:5` (FINDINGS 95, 137, 151).
- O21: applied in place, `one_more/order16_31/NOTES.md:7` (checks/orders16_21_exact, FINDINGS 137).
- O22: applied, `one_more/order16_31/NOTES.md:6` ("(Update 2026-12-11: lower bound now 30, FINDINGS 151.)").
- O23 (two items): applied, `one_more/order16_30/NOTES.md:8` and `one_more/order16_30b/NOTES.md:8`.
- O24: applied, `one_more/order17/NOTES.md:7` (FINDINGS 132, 145, 166).
- O25: applied, `one_more/order17b/NOTES.md:7`.
- O26, O27: applied in place, `one_more/order17c/NOTES.md:4` (checks/order17_exact, FINDINGS 145; 33 and 30: FINDINGS
  166, 151).
- O28: applied in place, `one_more/order17_32/NOTES.md:7` (FINDINGS 145 is dated 2026-12-08, before this note).
- O29: applied, `one_more/order18_34/REDUCTION.md:5` (FINDINGS 153, 164).
- O30, O31: applied, `one_more/LEADS.md:18` (FINDINGS 67, 71, 74; order 14 pointers).
- Not an item: the report suggests a date line for `one_more/order14_24_finish/NOTES.md`; not done (no source for the
  date in the file itself).

### moderate
- M1: applied in place, `moderate/explicit12/NOTES.md:3` (FINDINGS 156, 162).
- M2: applied in place, `moderate/explicit13/NOTES.md:3` (FINDINGS 162).
- M3: applied, `moderate/explicit14/NOTES.md:5`. Workstation (read-only, folder `rk_explicit14`): no PID of `pids.txt`
  alive; newest log 2026-12-09 09:54; no "ZERO GOOD" line in any log; 8 logs end "zeros 0, good 0", the other 18
  search logs have no end line (e.g. `fd_10` error, `fg_40` core dump). Outcome: nothing found. The folder is
  uncommitted; whether to commit it is for the supervisor.
- M4: applied, `moderate/explicit20to22/NOTES.md:5` (FINDINGS 127, 146, 138, 141).
- M5: applied in place, `moderate/explicit20b/NOTES.md:3` (FINDINGS 146).
- M6: applied in place, `moderate/explicit17to21/NOTES.md:3` (FINDINGS 122; 148, 149, 146).
- M7: applied, `moderate/explicit18two/NOTES.md:7` (36, FINDINGS 164).
- M8: applied, `moderate/explicit19two/NOTES.md:7` (39, FINDINGS 153).
- M9, M11: applied as one note at line 5 of `moderate/explicit2` to `explicit10/NOTES.md` and line 6 of
  `explicit11/NOTES.md` (counts of 2026-12-08, pointer to README; for explicit5, 6, 7, 8, 9, 10, 11 also: "Work in
  progress" and running jobs are the state of 2026-12-08). Whether the jobs named there (Q32a, Q32b, g14e) ended was not
  checked on the workstation.
- M10: applied, `moderate/explicit32/NOTES.md:81`. Workstation (read-only, folder `rk_explicit32`): no PID of
  `pids.txt` alive; newest log 2026-12-10 07:09; no "ZERO" line in V32e*_1 and X33e1_1 logs; `h16a` ended with 4 accepted
  first-part points; delayed `auto32` log empty.
- M12, M13: applied, modified, `moderate/dirk/NOTES.md:5`: the report says the next steps were done in dirk2; only the
  order-20 method with 41 stages was (FINDINGS 64); certification of order 19 was not done (FUTURE_TASKS Medium).
- M14: applied, `moderate/dirk2/NOTES.md:10` (FINDINGS 111, 125).
- M15: F item, not applied.

### parallel
- R1: applied in place, `parallel/README.md:3` (NOTES.md, FINDINGS 169).
- R2: applied, `parallel/NOTES.md:5`. Workstation (read-only, folder `rk_parallel`): no PID of `pids.txt` alive;
  newest files written 2026-12-09 about 13:00; the outcome of the runs is not recorded ("outcome not recorded").
- R3: applied in place, `parallel/PREFIX_LEMMA.md:3` (checks/parallel_a/CHECK.md Section 2; correction at line 117).
- R4: applied in place, `parallel/DEPTH_OF_CONSTRUCTION.md:5` (checks/parallel_a/CHECK.md Section 3).
- R5: applied, `parallel/LITERATURE.md:203` (FINDINGS 169).

### superlinear
- L1, L2, L3: applied, `superlinear/step_two/NOTES.md:6` (figures/lower_bounds.txt; FINDINGS 160, 163, 173).
- L4, L5: applied, `superlinear/PROOF.md:5` (FINDINGS 53, 55; lower_bounds.txt).

### quadratic
- Q1, Q2: applied, `quadratic/LEADS.md:5` (FINDINGS 53, 54, 55; FUTURE_TASKS High).
- Q3, Q4: applied, `quadratic/lower/NOTES.md:5` (FINDINGS 53, 54, 55).
- Q5: applied, modified, `quadratic/construct/NOTES.md:118`: the report says "done (F55)"; F55 reaches the constant 2/3
  for nonlinear problems by another route (linearization about a dense predictor), which does not show that this
  particular conjecture holds. The note says so.

### Observations outside these folders (report b)
- FUTURE_TASKS.md, DIRK order 19 with 37 stages: already corrected in commit 1feb331 (36 stages). Nothing to do.
- stage_bounds.md:6: fixed (see the top).

## F items (scratch copies and copies of Zhang's notes), for the supervisor; nothing was deleted
- O8: `one_more/order13_14_opt/tmp/n13/NOTES.md`: identical to the committed (HEAD) version of
  `one_more/order13_nonlinear/NOTES.md` (checked with diff against `git show HEAD:...`), including the stale line 3.
  Untracked; `order13_14_opt/NOTES.md:92` calls `tmp/` scratch.
- O15: `one_more/order15/tmp/sec9.md`, `sec9d.md`, `sec9g.md`: drafts of NOTES.md Section 9; not tracked by git.
- M15: copies of D. K. Zhang's AI-generated notes, not tracked: `moderate/dirk/tmp/zh/` (19 files, 16 of them
  `ai-generated_*`), `moderate/dirk2/tmp/zh/` (2 files), `moderate/explicit/tmp/zhang/` (7 entries, including
  `rational.md`, `realalg.md`, `CURRENT.md`).

## Found on the workstation that the supervisor may want to know (read-only checks, nothing started or stopped)
- The effective-order searches are still running: 31 of 34 jobs of `rk_effective/live_jobs.txt` alive at 04:50 on
  2026-12-11, pinned to cores 22-25, 27-30, 37-39, 41-63 according to that file; load average about 50. Some of these
  cores are listed as assigned to other agents in SUPERVISOR_STATE.md (2026-12-11 ~05:15 and ~05:30 entries).
- `rk_effective/methods_raw/s11_p9_eff_vpcat_p9s11r20_1.txt` (written 2026-12-10 21:51): 11 stages, effective order 9,
  for linear problems only according to the naming rule of `effective_order/README.md`; its header gives a defect of
  7e-103. FINDINGS 171 gives (9, 12) as the best linear case. Not checked by anyone, not copied.
- `rk_eff7`: all four msolve runs have ended (exit status 143), including the general system `elim_s7_p7.ms` after
  2353 s; output files empty.
