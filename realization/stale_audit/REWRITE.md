# Rewrite of the dated annotations of 2026-12-11 (2026-12-12)

One documentation agent, for the realization supervisor, at the user's request of 2026-12-12: out-of-date statements are overwritten rather than annotated ("version control keeps the history"). The annotations are those listed in `APPLIED.md` (129 items, commit aad3ce8). Split: (A) current-state files and status/summary lines at the top of task notes are overwritten with clean current text; (B) record files (task-note bodies, dated sections, `PLAN.md` outside status statements) keep their text, false statements are corrected in place, and superseded ones get one pointer at the top, "**Current status (2026-12-12):** ...". FINDINGS.md, CHECK.md files, `SUPERVISOR_STATE.md`, `cgpt/` and the folders other agents work in were not edited. Each new statement was checked against the cited source and against FINDINGS 1-222; where the state had moved on since 2026-12-11, the current state is written (marked "updated" below). No git command that changes anything was run; no workstation access (the workstation facts quoted in M3, M10, R2 are from the read-only check recorded in `APPLIED.md`).

Paths are relative to `realization/`. Line numbers are those after this rewrite. Report b's items O1-O31 and L1-L5 are listed with the same names as in `REPORT_b.md`; they are different items from report a's O1-O7.

## Report a (70 items)

| item | file:line | class | action | what, and source verified against |
|---|---|---|---|---|
| P1 | `PLAN.md`:5 | B | folded into top pointer | Rewritten as the file's single pointer; FINDINGS range 150-173 -> 150-222; the two superseded statements of P6 and P8 are named there. Sources: FINDINGS.md (items to 222), `stage_bounds.md`, `FUTURE_TASKS.md`. |
| P6 | `PLAN.md`:99 | B | folded into top pointer | Inline "update" removed; original text restored; pointer at line 5 says DIRK order 16 needs 25 or 26. Source: FINDINGS 81. |
| P8 | `PLAN.md`:101 | B | folded into top pointer | Inline "update" removed; pointer at line 5: explicit order 16 needs 30 or 31. Sources: FINDINGS 95, 137, 151. |
| T1 | `TEAM_RULES.md`:13 | A | overwritten | Now: cores assigned per task; all 64 physical cores allowed; total load at most about 64. Sources: project CLAUDE.md (load rule), `SUPERVISOR_STATE.md` line 14. |
| C1 | `cat10_theory/CONSTRAINTS.md`:7 | B | folded into top pointer | Pointer reworded. Sources: `PLAN.md` line 60 (the sentence on the stopped search is in the Phase 2 section; the annotation said Phase 1), FINDINGS 41. |
| X1 | `connections/NOTES.md`:16 | B | folded into top pointer | One pointer for X1-X6, updated beyond the annotation: effective order (FINDINGS 171, 172, 175, 185, 194, 200), parallel (169, 201, 204, 214), RKN (180, 196, 199); (d), (e) unchanged (`checks/order10_short/`, FINDINGS 41; the three LITERATURE files). |
| X2 | `connections/NOTES.md`:16 | B | folded into top pointer | Same pointer as X1. |
| X3 | `connections/NOTES.md`:16 | B | folded into top pointer | Same pointer as X1. |
| X4 | `connections/NOTES.md`:16 | B | folded into top pointer | Same pointer as X1. |
| X5 | `connections/NOTES.md`:16 | B | folded into top pointer | Same pointer as X1. |
| X6 | `connections/NOTES.md`:16 | B | folded into top pointer | Same pointer as X1. |
| D1 | `dirk/LEADS.md`:6 | B | folded into top pointer | Pointer reworded (D1-D3 in one). Sources: FINDINGS 57, 58 (`lower/NOTES.md` Theorem 9), 59 (Zhang's 11-stage order-10 method, 1205 trees), 70, 74, 75, 137, 146, 157, 165; README DIRK and explicit tables. |
| D2 | `dirk/LEADS.md`:6 | B | folded into top pointer | Pointer reworded (D1-D3 in one). Sources: FINDINGS 57, 58 (`lower/NOTES.md` Theorem 9), 59 (Zhang's 11-stage order-10 method, 1205 trees), 70, 74, 75, 137, 146, 157, 165; README DIRK and explicit tables. |
| D3 | `dirk/LEADS.md`:6 | B | folded into top pointer | Pointer reworded (D1-D3 in one). Sources: FINDINGS 57, 58 (`lower/NOTES.md` Theorem 9), 59 (Zhang's 11-stage order-10 method, 1205 trees), 70, 74, 75, 137, 146, 157, 165; README DIRK and explicit tables. |
| D4 | `dirk/lower/NOTES.md`:6 | B | folded into top pointer | Pointer renamed. Sources: FINDINGS 70, 75, 157, 165; `lower3/dirk_bounds.txt`; no later DIRK lower bound in FINDINGS 166-222. |
| D5 | `dirk/lower/NOTES.md`:6 | B | folded into top pointer | Pointer renamed. Sources: FINDINGS 70, 75, 157, 165; `lower3/dirk_bounds.txt`; no later DIRK lower bound in FINDINGS 166-222. |
| D6 | `dirk/lower2/NOTES.md`:6 | B | folded into top pointer | Pointer reworded ("do not change" now said to hold for orders 12-25). Sources: FINDINGS 81, 165. |
| D7 | `dirk/lower2/NOTES.md`:6 | B | folded into top pointer | Pointer reworded ("do not change" now said to hold for orders 12-25). Sources: FINDINGS 81, 165. |
| D8 | `dirk/order14/NOTES.md`:7 | B | folded into top pointer | Pointer renamed. Source: FINDINGS 70. |
| D9 | `dirk/order15/NOTES.md`:3 | A | overwritten | Status line: checked, existence proved. Sources: `checks/dirk_order15/CHECK.md`, FINDINGS 75. |
| D10 | `dirk/order16/NOTES.md`:6 | B | folded into top pointer | Pointer renamed. Sources: FINDINGS 79, 81. |
| D11 | `dirk/order16b/NOTES.md`:3 | A | overwritten | Status line. Sources: `checks/dirk_order16/CHECK.md`, FINDINGS 81. |
| D12 | `dirk/order17/NOTES.md`:3 | A | overwritten | Status line. Sources: `checks/dirk_order17/CHECK.md`, FINDINGS 93. |
| D13 | `dirk/order18/NOTES.md`:6 | B | folded into top pointer | Pointer; added: lower bound 30, 30 stages not excluded. Sources: FINDINGS 58, 94, 212; `order18b/NOTES.md` Credit. |
| D14 | `dirk/order20/NOTES.md`:5 | B | folded into top pointer | Pointer renamed. Source: FINDINGS 125. |
| D15 | `dirk/order20c/NOTES.md`:5 | B | folded into top pointer | Pointer renamed. Sources: FINDINGS 130, 135. |
| D16 | `dirk/order21/NOTES.md`:5 | B | folded into top pointer | Pointer renamed. Source: FINDINGS 135. |
| D17 | `dirk/order21b/NOTES.md`:5 | B | folded into top pointer | Pointer renamed. Source: FINDINGS 139. |
| D18 | `dirk/order22/NOTES.md`:5 | B | folded into top pointer | Pointer renamed. Source: FINDINGS 139. |
| D20 | `dirk/upper/NOTES.md`:7 | B | folded into top pointer | Inline note at the old line 186 removed; pointer added at the top. Sources: FINDINGS 70, 75, 79, 88, 94, 104, 125; README DIRK table (20, 23, 26, 29, 32, 36, 39). |
| D21 | `dirk/order14`, `order14_nonlinear`, `order15`, `order16`, `order16b`, `order17`, `order18` (NOTES.md, after "To commit") | B | annotation removed | The seven lines "(Note 2026-12-11: this folder was committed ..., commit X.)" after the "To commit" lines of `dirk/order14`, `order14_nonlinear`, `order15`, `order16`, `order16b`, `order17`, `order18` (NOTES.md) were deleted; the "To commit" lines are a record and stay. Commits verified with `git log --diff-filter=A`: 3c5ddf5, 3258451, 3dce18e, 1ad4dfe, 6cbb9b2, 486b764, 9b33aae (all 2026-12-08). |
| E1 | `effective_order/README.md`:3 | A | overwritten | Line 3 overwritten, and a "Current results" paragraph added (line 5). Sources: `checks/effective_order_a/`, `_b/`; FINDINGS 171, 175, 185, 194, 200. |
| E2 | `effective_order/README.md`:33 | A | overwritten | File list completed with all current subfolders and their FINDINGS items and checks (FINDINGS 172, 175, 185, 194, 195, 200; check folders listed in `checks/`; `seff7_repeated/NOTES.md` header says interim, not checked). |
| E3 | `effective_order/NOTES.md`:3 | A | overwritten | Status line. Sources: `checks/effective_order_a/`, `_b/`, FINDINGS 171. |
| E4 | `effective_order/NOTES.md`:5 | B | folded into top pointer | Pointer (E4-E6 and E8's "Next step 1" in one), updated beyond the annotation: the searches were stopped on 2026-12-11 (21 jobs at 04:59 by the NOTES2 agent, 8 more at ~07:00 with the user's approval), no method at (8,9), (9,11), (10,13), (10,14); the 11-stage method is now FINDINGS 175. Sources: `NOTES2.md` Section 1.1-1.2; `SUPERVISOR_STATE.md` (2026-12-11 ~07:00); FINDINGS 175, 185, 194, 200. |
| E5 | `effective_order/NOTES.md`:5 | B | folded into top pointer | Same pointer as E4. |
| E6 | `effective_order/NOTES.md`:5 | B | folded into top pointer | Same pointer as E4. |
| E7 | `effective_order/subgroup_BD/NOTES.md`:3 | A | overwritten | Status line. Sources: `checks/subgroup_BD_a/`, `_b/`, FINDINGS 172. |
| E8 | `effective_order/lower7/NOTES.md`:12 | B | folded into top pointer | Paragraph (already rewritten by the checkers) renamed; FINDINGS 200 added; four references "update paragraph" changed to "status paragraph". Sources: FINDINGS 185, 200; `FUTURE_TASKS.md` Medium. |
| E9 | `effective_order/LITERATURE.md`:5 | B | folded into top pointer | Inline update in item 3 removed; pointer at the top: S_eff(6) = 6 proved. Sources: FINDINGS 171, 194. |
| G1 | `growth/PROOF.md`:7 | B | folded into top pointer | Pointer; FINDINGS 205 added. Sources: FINDINGS 151, 153, 160, 161, 163, 164, 166, 173, 205; `figures/lower_bounds.txt`. |
| G2 | `growth9/NOTES.md`:7 | A | overwritten | Status line overwritten, including the next sentence ("general lower bounds do not change yet"). Sources: FINDINGS 153; `growth9b/NOTES.md`. |
| G3 | `growth10/NOTES.md`:5 | B | folded into top pointer | Pointer; (a) corrected beyond the annotation: 6q-18 holds for p = 2q >= 18 (FINDINGS 164), and FINDINGS 205 added; (b), (c) unchanged (FINDINGS 163; `growth11/NOTES.md` Status, which says m1 = 7 is false for functionals: growth10 Section 9 labels m1 = 7 as an assumption, so it is superseded, not a false statement). |
| G4 | `growth10/NOTES.md`:5 | B | folded into top pointer | Same pointer as G3. |
| G5 | `growth10/NOTES.md`:5 | B | folded into top pointer | Same pointer as G3. |
| G6 | `growth11/NOTES.md`:5 | B | folded into top pointer | Pointer; 349 at order 100 -> 351 (FINDINGS 205); 143 at order 50 unchanged. Sources: FINDINGS 163, 173, 205; `figures/lower_bounds.txt`. |
| G7 | `growth11/NOTES.md`:5 | B | folded into top pointer | Pointer; 349 at order 100 -> 351 (FINDINGS 205); 143 at order 50 unchanged. Sources: FINDINGS 163, 173, 205; `figures/lower_bounds.txt`. |
| G8 | `growth12/NOTES.md`:5 | B | folded into top pointer | Pointer; raised orders now 46-56 and 64-100. Sources: FINDINGS 173, 205; header of `figures/lower_bounds.txt`. |
| G9 | `growth13/NOTES.md`:3 | A | overwritten | Status line. Sources: `checks/growth13_a/`, `_b/`; FINDINGS 173. |
| G10 | `growth13/NOTES.md`:5 | B | folded into top pointer | Pointer (G10, G11). Source: `FUTURE_TASKS.md` line 12 (High, stages per order). |
| G11 | `growth13/NOTES.md`:5 | B | folded into top pointer | Same pointer; H1 status updated beyond the annotation. Sources: FINDINGS 187, 192, 205, 210. |
| L1 | `linear/README.md`:21 | A | overwritten | "Open" paragraph overwritten; order 15 state. Sources: `FUTURE_TASKS.md` High; `one_more/order15_27c/NOTES.md` Section 0. |
| L2 | `linear/README.md`:21 | A | overwritten | Order 14 state overwritten with the current one. Sources: FINDINGS 208, 213, 215. |
| L3 | `linear/README.md`:14 | A | overwritten | Table rows added (150, 173, 205; 208, 213, 215); the update paragraph deleted. Sources: those items; `stage_bounds.md` note ¶ (the 205 bounds are from the caterpillar conditions). |
| N1 | `nonlinear/COMPARISON.md`:7 | B | folded into top pointer | Pointer; 349 -> 351. Sources: FINDINGS 55, 56, 161, 163, 173, 205; `figures/lower_bounds.txt`. |
| N2 | `nonlinear/COMPARISON.md`:7 | B | folded into top pointer | Pointer; 349 -> 351. Sources: FINDINGS 55, 56, 161, 163, 173, 205; `figures/lower_bounds.txt`. |
| N3 | `nonlinear/LEADS.md`:5 | B | folded into top pointer | Pointer renamed. Sources: FINDINGS 55; `build/NOTES.md` line 16 (55, 111, 180). |
| N4 | `nonlinear/build/NOTES.md`:5 | B | folded into top pointer | Pointer. Source: README (47 stages at order 20). |
| NN1 | `nonneg/order6/NOTES.md`:5 | B | folded into top pointer | Pointer renamed. Source: FINDINGS 73. |
| NN2 | `nonneg/order6/NOTES.md`:5 | B | folded into top pointer | Same pointer. |
| NN3 | `nonneg/structure/NOTES.md`:5 | B | folded into top pointer | Pointer renamed. Sources: FINDINGS 69, 73. |
| NN4 | `nonneg/construct/NOTES.md`:7 | B | folded into top pointer | Inline update at the end of Section 7 removed; pointer at the top. Source: FINDINGS 73. |
| NN5 | `nonneg/LEADS.md`:7 | B | folded into top pointer | Inline update removed; pointer at the top. Sources: FINDINGS 61, 73; `structure/NOTES.md` Proposition 5. |
| O1 | `order11/NOTES.md`:3 | A | overwritten | Status line. Source: FINDINGS 42. |
| O2 | `order11/SHARED.md`:3 | A | overwritten | Status line. Source: FINDINGS 42. |
| O3 | `order8/SHARED.md`:3 | A | overwritten | Status line. Source: FINDINGS 39. |
| O4 | `order9/SHARED.md`:3 | A | overwritten | Status line. Source: FINDINGS 40 (`checks/order9/CHECK_ORDER9.md`). |
| O5 | `order12/README.md`:37 | A | overwritten | "Open" section overwritten with the answers. Sources: FINDINGS 49, 50 (`superlinear/PROOF.md` Corollary 2), 63, 67, 74. |
| O6 | `order11/PROOF.md`:6 | B | folded into top pointer | Inline update at the old line 132 removed; pointer at the top (the minima 19, 22 at p = 12, 13, so ceil(3p/2) is not attained there). Sources: FINDINGS 46, 49, 60, 63. |
| O7 | `order12/NOTES.md`:5 | B | folded into top pointer | Pointer renamed. Source: FINDINGS 46. |

## Report b (59 items)

| item | file:line | class | action | what, and source verified against |
|---|---|---|---|---|
| O1 | `one_more/order14_nonlinear/NOTES.md`:5 | B | folded into top pointer | Pointer renamed. Sources: FINDINGS 74, 80. |
| O2 | `one_more/order14_proof{,2..12}/NOTES.md`:5 | B | folded into top pointer | One pointer at line 5 of each of the 12 files (identical before), updated beyond the annotation with FINDINGS 208, 213, 215. Source of "judged unlikely to finish": `prompts/chatgpt_2026-12-09_order14_24.md` line 6. |
| O3 | `one_more/order14_proof{,2..12}/NOTES.md`:5 | B | folded into top pointer | One pointer at line 5 of each of the 12 files (identical before), updated beyond the annotation with FINDINGS 208, 213, 215. Source of "judged unlikely to finish": `prompts/chatgpt_2026-12-09_order14_24.md` line 6. |
| O4 | `one_more/order14/NOTES.md`:5 | B | folded into top pointer | Pointer, updated with FINDINGS 208, 213, 215. |
| O5 | `one_more/order14_idea/NOTES.md`:5 | B | folded into top pointer | Pointer, updated with FINDINGS 208, 213, 215. |
| O6 | `one_more/order14_24_branches/NOTES.md`:30 | A/B | overwritten | Summary (A): the update paragraph deleted, the bullet on exactness of the list overwritten (it also carried the branch agent's own wrapper "Superseded 2026-12-11"), and a current-status bullet added. Jobs section (B, dated 2026-12-09): the update paragraph at the old line 443 deleted; the Summary bullet says none of the jobs runs. Sources: FINDINGS 208 (1200 primes), 213, 215. |
| O7 | `one_more/order13_nonlinear/NOTES.md`:3 | A | overwritten | Status line. Source: FINDINGS 71. |
| O9 | `one_more/order14_nonlinear2/NOTES.md`:3 | A | overwritten | Status line. Source: FINDINGS 74. |
| O10 | `one_more/order13_14_opt/NOTES.md`:3 | A | overwritten | Status line (O10, O11). Source: the user's decision of 2026-12-08 that only stage counts matter (project memory note). |
| O11 | `one_more/order13_14_opt/NOTES.md`:3 | A | overwritten | Same line. Source: FINDINGS 80 (supervisor's program, 53,272 conditions). |
| O12 | `one_more/order15/NOTES.md`:5 | B | folded into top pointer | Pointer renamed ("30 to 31" -> "30 and 31"). Sources: FINDINGS 82, 95, 137, 151; `checks/order15_28/`; `FUTURE_TASKS.md` High. |
| O13 | `one_more/order15/NOTES.md`:5 | B | folded into top pointer | Pointer renamed ("30 to 31" -> "30 and 31"). Sources: FINDINGS 82, 95, 137, 151; `checks/order15_28/`; `FUTURE_TASKS.md` High. |
| O14 | `one_more/order15/NOTES.md`:5 | B | folded into top pointer | Pointer renamed ("30 to 31" -> "30 and 31"). Sources: FINDINGS 82, 95, 137, 151; `checks/order15_28/`; `FUTURE_TASKS.md` High. |
| O16 | `one_more/order15_27b/NOTES.md`:7 | B | folded into top pointer | Pointer; "corrected" -> "superseded" because the source `order15_27c/NOTES.md` is not checked by anyone else, so item 3 is not corrected in place; "still undecided" added (FUTURE_TASKS High). |
| O17 | `one_more/order15_27/NOTES.md`:7 | B | folded into top pointer | Pointer (O17, O18), same reasoning as O16. Source: `order15_27c/NOTES.md` Section 0 (unchecked). |
| O18 | `one_more/order15_27/NOTES.md`:7 | B | folded into top pointer | Same pointer. |
| O19 | `one_more/order16/NOTES.md`:5 | B | folded into top pointer | Pointer renamed. Sources: FINDINGS 95, 137, 151. |
| O20 | `one_more/order16/NOTES.md`:5 | B | folded into top pointer | Same pointer. |
| O21 | `one_more/order16_31/NOTES.md`:7 | A | overwritten | Status line. Source: FINDINGS 137 (`checks/orders16_21_exact/`). |
| O22 | `one_more/order16_31/NOTES.md`:6 | A | overwritten | Result line: lower bound 30. Source: FINDINGS 151. |
| O23a | `one_more/order16_30/NOTES.md`:6 | A | overwritten | Result line overwritten ("bounds stay ... 29"); update paragraph deleted. Sources: FINDINGS 95, 137, 151; FUTURE_TASKS High. |
| O23b | `one_more/order16_30b/NOTES.md`:6 | A | overwritten | Same. |
| O24 | `one_more/order17/NOTES.md`:7 | B | folded into top pointer | Pointer renamed. Sources: FINDINGS 132, 145, 166. |
| O25 | `one_more/order17b/NOTES.md`:7 | A | overwritten | Result line. Sources: FINDINGS 132, 145, 166. |
| O26 | `one_more/order17c/NOTES.md`:4 | A | overwritten | Status line (O26, O27). Source: FINDINGS 145. |
| O27 | `one_more/order17c/NOTES.md`:4 | A | overwritten | Same line, and the Result line's lower bound 32 -> 33. Sources: FINDINGS 151, 166. |
| O28 | `one_more/order17_32/NOTES.md`:7 | A | false-corrected | "best known method: 35, numerical" was false when written (FINDINGS 145, exact 35-stage methods, is of 2026-12-08; this note is of 2026-12-09); now "35 stages, with exact methods proved to exist". |
| O29 | `one_more/order18_34/REDUCTION.md`:3 | A | overwritten | Status line ("lower bound stays 34") overwritten; update paragraph deleted. Sources: FINDINGS 153, 164. |
| O30 | `one_more/LEADS.md`:6 | B | folded into top pointer | Paragraph after the table moved to the top as the pointer (O30, O31), updated with FINDINGS 208, 213, 215. Sources: FINDINGS 67, 71, 74; README. |
| O31 | `one_more/LEADS.md`:6 | B | folded into top pointer | Same pointer. |
| M1 | `moderate/explicit12/NOTES.md`:3 | A | overwritten | Result line. Sources: FINDINGS 156, 162. |
| M2 | `moderate/explicit13/NOTES.md`:3 | A | overwritten | Summary line. Source: FINDINGS 162. |
| M3 | `moderate/explicit14/NOTES.md`:3 | A | overwritten | State line overwritten; update paragraph merged into it. Sources: `SUPERVISOR_STATE.md` lines 532, 556 (all jobs ended 2026-12-09 without a zero; fg/fh signal 6); APPLIED.md M3 for the log details (workstation not rechecked); README (100, 107); `git status` (folder untracked). |
| M4 | `moderate/explicit20to22/NOTES.md`:5 | A/B | overwritten | Date/status line: "Work in progress" and "no existence proofs" removed; pointer renamed. Sources: FINDINGS 127, 138, 141, 146. |
| M5 | `moderate/explicit20b/NOTES.md`:3 | A | overwritten | Status line. Source: FINDINGS 146. |
| M6 | `moderate/explicit17to21/NOTES.md`:3 | A | overwritten | Status line; updated beyond the annotation (orders 21, 22: 52, 56). Sources: FINDINGS 97, 99, 122, 138, 141, 146, 148, 149. |
| M7 | `moderate/explicit18two/NOTES.md`:7 | A | overwritten | Result line. Source: FINDINGS 164. |
| M8 | `moderate/explicit19two/NOTES.md`:7 | A | overwritten | Result line. Source: FINDINGS 153 (5q-6 = 39 at p = 19). |
| M9 | `moderate/explicit2..explicit10/NOTES.md`:5, `explicit11/NOTES.md`:6 | B | folded into top pointer | Pointer renamed in all 10 files; for explicit5-11 the series continuation updated: `explicit32` then `diag32`, `explicit33`, `explicit34` (FINDINGS 193, 203, 219; their headers; explicit33 uses E5's notation). The jobs named there were not checked on the workstation (as in APPLIED.md). |
| M11 | `moderate/explicit2..explicit10/NOTES.md`:5, `explicit11/NOTES.md`:6 | B | folded into top pointer | Pointer renamed in all 10 files; for explicit5-11 the series continuation updated: `explicit32` then `diag32`, `explicit33`, `explicit34` (FINDINGS 193, 203, 219; their headers; explicit33 uses E5's notation). The jobs named there were not checked on the workstation (as in APPLIED.md). |
| M10 | `moderate/explicit32/NOTES.md`:6 | B | folded into top pointer | Paragraph in the dated Section 8 removed; pointer at the top, updated with FINDINGS 193, 203, 219. Workstation facts quoted from APPLIED.md M10 (not rechecked). |
| M12 | `moderate/dirk/NOTES.md`:5 | B | folded into top pointer | Pointer renamed (M12, M13). Sources: FINDINGS 64, 104, 111, 125; FUTURE_TASKS Medium (DIRK order 19, 36 stages). |
| M13 | `moderate/dirk/NOTES.md`:5 | B | folded into top pointer | Same pointer. |
| M14 | `moderate/dirk2/NOTES.md`:10 | A | overwritten | Results item 1. Sources: FINDINGS 111, 125. |
| R1 | `parallel/README.md`:3 | A | overwritten | Line 3 overwritten (list of result files) and a "Current results" paragraph added. Sources: FINDINGS 169, 179, 184, 197, 201, 204, 206, 207, 214. |
| R2 | `parallel/NOTES.md`:5 | B | folded into top pointer | Pointer; "S_dep(8) and P(9) are still open" replaced by the current state. Sources: FINDINGS 179, 201, 206; workstation facts from APPLIED.md R2 (not rechecked). Also overwritten in the status line 3: "`PREFIX_LEMMA.md` and `DEPTH_OF_CONSTRUCTION.md` have one check only and are not committed yet" (FINDINGS 184; commit 08c9d3d). |
| R3 | `parallel/PREFIX_LEMMA.md`:3 | A | overwritten | Status line. Sources: `checks/parallel_a/` Section 2, `parallel_prefix_a/`, `_b/`; FINDINGS 184. |
| R4 | `parallel/DEPTH_OF_CONSTRUCTION.md`:5 | A | overwritten | Status line. Sources: `checks/parallel_a/` Section 3, `parallel_prefix_a/`, `_b/`; FINDINGS 184. |
| R5 | `parallel/LITERATURE.md`:3 | B | folded into top pointer | Inline update in item 2 removed; pointer at the top. Source: FINDINGS 169. |
| L1 | `superlinear/step_two/NOTES.md`:6 | B | folded into top pointer | Pointer (L1-L3); 349 -> 351 and N(3,3), N(3,2), N(4,2) = 27, 20, 34 (FINDINGS 205); N(2,4) = 18 (FINDINGS 173). Sources: FINDINGS 153, 160, 161, 163, 173, 205; `figures/lower_bounds.txt`. |
| L2 | `superlinear/step_two/NOTES.md`:6 | B | folded into top pointer | Pointer (L1-L3); 349 -> 351 and N(3,3), N(3,2), N(4,2) = 27, 20, 34 (FINDINGS 205); N(2,4) = 18 (FINDINGS 173). Sources: FINDINGS 153, 160, 161, 163, 173, 205; `figures/lower_bounds.txt`. |
| L3 | `superlinear/step_two/NOTES.md`:6 | B | folded into top pointer | Pointer (L1-L3); 349 -> 351 and N(3,3), N(3,2), N(4,2) = 27, 20, 34 (FINDINGS 205); N(2,4) = 18 (FINDINGS 173). Sources: FINDINGS 153, 160, 161, 163, 173, 205; `figures/lower_bounds.txt`. |
| L4 | `superlinear/PROOF.md`:5 | B | folded into top pointer | Pointer (L4, L5); FINDINGS 205 added. Sources: FINDINGS 53, 55, 153, 160, 161, 163, 173, 205. |
| L5 | `superlinear/PROOF.md`:5 | B | folded into top pointer | Pointer (L4, L5); FINDINGS 205 added. Sources: FINDINGS 53, 55, 153, 160, 161, 163, 173, 205. |
| Q1 | `quadratic/LEADS.md`:3 | A | overwritten | Status line overwritten and the update paragraph merged into it (Q1, Q2); FINDINGS 222 added (the counting argument cannot exceed 1/(3 sqrt 2)). Sources: FINDINGS 53, 54, 55, 222; FUTURE_TASKS High. |
| Q2 | `quadratic/LEADS.md`:3 | A | overwritten | Status line overwritten and the update paragraph merged into it (Q1, Q2); FINDINGS 222 added (the counting argument cannot exceed 1/(3 sqrt 2)). Sources: FINDINGS 53, 54, 55, 222; FUTURE_TASKS High. |
| Q3 | `quadratic/lower/NOTES.md`:5 | B | folded into top pointer | Pointer renamed (Q3, Q4); "1.886 of Section 7" -> "(Corollary 2 and Section 7)". Sources: FINDINGS 53, 54, 55. |
| Q4 | `quadratic/lower/NOTES.md`:5 | B | folded into top pointer | Pointer renamed (Q3, Q4); "1.886 of Section 7" -> "(Corollary 2 and Section 7)". Sources: FINDINGS 53, 54, 55. |
| Q5 | `quadratic/construct/NOTES.md`:5 | B | folded into top pointer | Inline update at the old line 118 (Section 7) removed; pointer at the top. Source: FINDINGS 55. |

## Counts

Items: 70 + 59 = 129. annotation removed: 1; false-corrected: 1; folded into top pointer: 82; overwritten: 45.

## Also changed (not among the 129 items)

- `../stage_bounds.md`:6 (the "also changed" item of `APPLIED.md`; class A): "last updated 2026-12-11 (the latest item cited is FINDINGS 203)" -> "last updated 2026-12-12 (the latest item cited is FINDINGS 221)" (the file cites FINDINGS 205, 218, 219, 221; checked with grep).
- Status lines next to an annotated line that were out of date in the same way (class A): `growth9/NOTES.md` ("So the general lower bounds do not change yet"), `one_more/order16_30/NOTES.md` and `order16_30b/NOTES.md` (Result: "bounds stay ... 29"), `one_more/order17c/NOTES.md` (Result: lower bound 32), `one_more/order18_34/REDUCTION.md` ("the lower bound at order 18 stays 34"), `moderate/explicit20to22/NOTES.md` ("Work in progress", "no existence proofs"), `parallel/NOTES.md`:3 (PREFIX_LEMMA and DEPTH_OF_CONSTRUCTION "one check only, not committed"), `one_more/order14_24_branches/NOTES.md` Summary (the branch agent's own wrapper "Superseded 2026-12-11"). Sources as in the rows above.
- `effective_order/lower7/NOTES.md`: four references to "the update paragraph" now say "the status paragraph".

## Where the state had moved on since the annotations of 2026-12-11

The new text gives the current state: lower bound at order 100 is 351, not 349, and the raised orders are 46-56 and 64-100 (FINDINGS 205; G6-G8, N1-N2, L1-L3 of report b); 6q-18 holds from p = 18, not 20 (FINDINGS 164; G3); H1 status (FINDINGS 192, 205, 210; G10-G11); order 14 with 24 stages: branch 1, the A2 cases and one B-B pair excluded (FINDINGS 208, 213, 215; L2, O2-O6, O30-O31 of report b); effective order (S_eff(6) = 6 proved, S_eff^lin(9) <= 11, searches stopped; FINDINGS 175, 194, 200; X1, E1-E6, E8-E9); parallel methods (FINDINGS 179-214; X1, R1, R2); RKN (FINDINGS 196, 199; X1); explicit methods at orders 32-34 (FINDINGS 193, 203, 219; M9-M11); explicit methods at orders 21, 22 (52, 56; M6); the counting constant (FINDINGS 222; Q1-Q2).

## Findings while checking

- C1: the sentence on the stopped search is in the Phase 2 section of `PLAN.md` (line 60), not Phase 1 as the annotation said.
- O28 of report b: the note of 2026-12-09 called the best order-17 method "numerical", although FINDINGS 145 (exact 35-stage methods) is of 2026-12-08: a false statement, corrected in place.
- Other dated annotations of 2026-12-11 that are not from the audit were left as they are, since they are not in `APPLIED.md` and some are in files of other agents or in check reports: `effective_order/NOTES.md`:56 ("[Update 2026-12-11: the paper is in `literature/` ...]"), `certified_numerics/NOTES.md`:479, `growth14/NOTES.md`:91, `recipe_enum/NOTES.md`:272, `lift_play7/NOTES.md` (5 places), `relaxed_games/NOTES.md` (8), `relaxed_games/NOTES2.md` (2), `dirk/lower/NOTES.md`:97, `FUTURE_TASKS.md`:47, `FINDINGS.md` line 628 ("wording corrected 2026-12-11"), and `one_more/order14_24_branches/NOTES.md`:150 ("**Superseded 2026-12-11:** completeness is exact ...", the branch agent's own marker in the record section on branch 1; left as it is). The second pass below handles all of them; `FINDINGS.md`:628, `growth14/NOTES.md`:91 and `one_more/order14_24_branches/NOTES.md`:150 are left as they are, for the reasons given there.

## Statements that could not be verified here (content kept unchanged, only moved or reworded)

1. M3 (`moderate/explicit14/NOTES.md`): the log details (eight logs ending "zeros 0, good 0", 18 without an end line, `fd_10` error, `fg_40` core dump). `SUPERVISOR_STATE.md` (lines 532, 556) confirms that all jobs ended on 2026-12-09 without a zero and that `fg`/`fh` aborted with signal 6; the per-log details come only from the workstation check of 2026-12-11 recorded in `APPLIED.md` (no workstation access in this task).
2. M10 (`moderate/explicit32/NOTES.md`): that the jobs of Section 8 ended without a "ZERO" line, `h16a` with 4 accepted points, `auto32` log empty: only from `APPLIED.md` M10.
3. R2 (`parallel/NOTES.md`): that no PID of `rk_parallel/pids.txt` was alive on 2026-12-11 and the newest outputs are of 2026-12-09 about 13:00; the outcome of those searches is not recorded anywhere I found.
4. O6 of report b (`one_more/order14_24_branches/NOTES.md`): "none of the jobs under 'Jobs left running' is running" is from the branch agent's own text of 2026-12-11; not rechecked.
5. O16-O18 of report b (`one_more/order15_27/`, `order15_27b/`): the statement that item 3 of those notes is wrong rests on `order15_27c/NOTES.md`, Section 0, which nobody else has checked. Item 3 was therefore not corrected in place; the pointer says "superseded by ... (not checked by anyone else)".
6. M9/M11 (`moderate/explicit5`..`explicit11`): whether the jobs named there (for example Q32a, Q32b, g14e) ended was not checked; the pointers say only that they are the state of 2026-12-08.

## Second pass (2026-12-12): fixes from the check, FUTURE_TASKS.md, and the other annotations of 2026-12-11

One documentation agent, for the realization supervisor. Same rule as above (A: current-state text overwritten; B: record, false statements corrected in place, superseded ones in one "**Current status (2026-12-12):**" pointer at the top). No git command that changes anything; no workstation access; FINDINGS.md, CHECK.md files, `SUPERVISOR_STATE.md` and the folders in active use were not edited.

### Errors and minor points of `../checks/stale_rewrite/CHECK.md`

| item | file:line | action and source |
|---|---|---|
| 1 | this file, row T1 | Source corrected (`SUPERVISOR_STATE.md`:14). |
| 2, 3 | `effective_order/NOTES.md`:5 | (a) "none found a method for all rooted trees at ..."; (b) "54 more methods of effective order 9, among them an 11-stage method ... for linear problems" (FINDINGS 175; `NOTES2.md` 1.3: 54 files, including `s11_p9_eff_vpcat_p9s11r20_1.txt`). |
| 4, 10 | `effective_order/README.md`:37-38 | Split into `seff7/` (FINDINGS 200, `../checks/seff7_a/`, `../checks/seff7_b/`) and `seff7_search/` (node gaps bounded below; no candidate in 130,683 real and 24,676 complex starts, `seff7_search/NOTES.md` Section 0; checked twice, `../checks/seff7_search_a/`, `../checks/seff7_search_b/`; not yet in FINDINGS: no item mentions it except 200's "a larger, better aimed search is running"). All check paths written in full; all resolve. |
| 4 | `effective_order/lower7/NOTES.md`:12 | "(FINDINGS 200, `../seff7/`; also `../seff7_search/`, not yet in FINDINGS)". |
| 5 | `parallel/README.md`:5, `connections/NOTES.md`:16, `parallel/LITERATURE.md`:3 | P(7) = 2 exactly and P(11) <= 3 (FINDINGS 204, "Consequences"), P(8) = 2 numerically (169), P(9) <= 3 exact (201); text as in the check. |
| 6 | `parallel/README.md`:5, `parallel/NOTES.md`:5 | "S_dep(8) = 11 ..., with numerical 11-stage methods (FINDINGS 179)". |
| 7 | `dirk/upper/NOTES.md`:7 | `../../README.md` -> `../../../README.md` (resolves to the root README). |
| 8 | `growth9/NOTES.md`:5, 7 | Record line: "Apart from the status line that follows, the text below is unchanged ..."; line 7 now begins "**Current status:**" (FINDINGS 153). |
| 9 | this file, "Findings while checking" | `one_more/order14_24_branches/NOTES.md`:150 added to the list of annotations left as they are (record section of the branch agent). |

### FUTURE_TASKS.md (class A, overwritten)

- High, "Order 14 with 24 stages": current state from FINDINGS 208 (branch 1 excluded over Q), 215 (A2: three subcases excluded given quoted inputs; common quartic/common quartic checked once), 213 (I-alpha/II-beta excluded; six B-B pairs open, listed); branch 2 claimed by ChatGPT, unchecked (215). Round-5 workstation runs summarized from `one_more/order14_24_round5_runs/NOTES.md` as of its last entry (2026-12-12, 03:10-07:00): identities for the sources `Ib`, `IIa` reconstructed from 600 primes, exact on the first 177 and 26 fibres [X]; full verification estimated at 150-250 core-hours for `Ib` [H]; the II-beta/II-beta interpolation incomplete at 2,048 lines and stopped as not feasible in that run's budget [M]; three direct msolve runs killed at 30 GB. (That folder was only read.)
- Medium, H1 (`FUTURE_TASKS.md`:47 "[Corrected 2026-12-11 ...]", and the "[2026-12-11] Still open" and "Caution (2026-12-11 ...)" wrappers of the same entry): rewritten as one current entry. Sources: FINDINGS 187 (H1, model+, 154,000 spaces), 192 (Lemma M proved and checked twice, `checks/h1_a/` and `h1_b/`; Lemma I false), 205 (cap x <= kappa(kappa+1), the (5,3)/(7,4) reduction), 210 (Claim D, T1(3) false, T1k(3) open, H1 paused by the user). The old "(unchecked)" for Lemma M was out of date.
- Medium, "Parallel methods" (same wrapper style, "(2026-12-11: ...)", not in the supervisor's list): rewritten with FINDINGS 168, 169, 179, 201, 204, 206, 207.

### Other annotations dated 2026-12-11 (not in `APPLIED.md`)

| file:line (before) | class | action | source verified against |
|---|---|---|---|
| `effective_order/NOTES.md`:56 "[Update 2026-12-11: the paper is in `literature/` ...]" | B | folded into the top pointer as (d) | `LITERATURE.md` top (Butcher and Sanz-Serna 1996 read; contains p <= S_eff(p)); `seff6/NOTES.md`, `hankel/NOTES.md` cite it. |
| `certified_numerics/NOTES.md`:479 "*Update 2026-12-11 (supervisor):* ... stopped" | B | folded into a new top pointer | `SUPERVISOR_STATE.md`:378 (~06:30, the supervisor stopped the leftover job; "nothing depended on it"); FINDINGS 178. Also line 3 (class A status line) "Not checked by anyone else." deleted: false since the checks of line 13 (`checks/certified_numerics_a/`, `_b/`). |
| `growth14/NOTES.md`:91 "*Note added 2026-12-11.*" | B | left unchanged; new top pointer added | The note is part of the text checked twice (FINDINGS 187), carries the checks' corrections and is not false or superseded. The pointer gives the later H1 work: FINDINGS 192 (Lemma M, Lemma I false), 205, 210 (H1 paused). |
| `recipe_enum/NOTES.md`:272 "[corrected 2026-12-11, `../diag32/NOTES.md`: ...]" | B | false statement corrected in place; outcome folded into a new top pointer | "It has no complete zero yet" was false when written (08:05): `diag32/NOTES.md` table, first zero after 4,274 s of process c40, which started at 06:01 (so about 07:12; the annotation said 07:13); 231 zeros, two 115-stage methods (FINDINGS 193). Line 3 (class A) "Work in progress; this file is updated as the work goes" deleted (the work is FINDINGS 181, checked twice). |
| `lift_play7/NOTES.md`:22, 31, 34, 207, 209 "[corrected 2026-12-11, checks growth_measure_a/b: ...]" | B | false statements corrected in place (bracket and the false text replaced by the correct statement); new top pointer | FINDINGS 188 (the distinct-node bounds d_5 >= 6, d_6 >= 8, d_7 >= 10, d_8 >= 12 are not proved; proved for tableau ends: d_4..d_8 >= 4, 5, 7, 9, 11; for game plays only d_4 >= 4, `checks/growth_measure_b/CHECK.md` 4a), 176, 182; `checks/relaxed_games_a/CHECK.md` (F_q searches: no d_4 <= 3 over F_11, F_13, no d_5 <= 5 over F_13). |
| `relaxed_games/NOTES.md`:32, 53, 113, 136, 237, 247, 286 (same brackets) | B | false statements corrected in place; where a "[corrected, check A]" sentence was itself false (bounds 10, 12 "proved for ends of tableaux"), its text was corrected and the marker kept | FINDINGS 188, 176, 182 as above. |
| `relaxed_games/NOTES.md`:283 "**Update (2026-12-11).**" | B | folded into a new top pointer | FINDINGS 176 (exact plays), 188, 182 (H1' false). |
| `relaxed_games/NOTES2.md`:157, 187 (brackets) and the table header "(see the correction below ...)" | B | false statements corrected in place: proved tableau-end bounds 9, 11, 14, 16, 18 at k = 7..11, gaps 1, 2, 2, 4 (not 0, 1, 2, 4) | FINDINGS 188; 153 (d_9 >= 14) and growth by two from k = 5. |
| `relaxed_games/NOTES2.md`:15 "**Superseded (2026-12-11).**" and :203 "**Update after the checks (2026-12-11).**" | B | folded into a new top pointer | FINDINGS 176 (exact plays; the codimension-one condition after stage 10 explains the failed attempt of A1), 182 and `checks/relaxed_games_b/` (H1'' and H1 false in the free-reuse relaxation). |
| `dirk/lower/NOTES.md`:97 "(corrected 2026-12-11, `realization/zhang_review/DIRK.md`, checked twice)" | B | wrapper removed, correction kept in place: "(`../../zhang_review/DIRK.md`, checked twice; FINDINGS 211)" | The original "at p = 11 the best method has 14" was false when written (2026-12-08): Zhang's real 13-stage method was committed 2026-11-29 (`checks/zhang_review_a/CHECK.md`, lines 181-183; the local clone in `external/` is shallow, so the date could not be rechecked here). |
| `FUTURE_TASKS.md`:47 | A | overwritten (see above) | |
| `FINDINGS.md`:628 "(wording corrected 2026-12-11 after the review ...)" | B | left as is | True: DIRK methods with 20, 23, 26, 29, 32, 36, 39 stages at orders 14-20 (items 70-125) against Zhang's 21, 24, 27, 30, 34, 38, 42 (item 58). |

Not handled (seen while working, not in the supervisor's list): `effective_order/LITERATURE.md`:3 "[Correction 2026-12-11, ...]" (record file; the correction is true and in place) and `FINDINGS.md`:566 "**Update (2026-12-11, ...)**".
Also changed: `parallel/NOTES2.md`:3-4, two supervisor pointers "[2026-12-11, supervisor]" at the top (the first says P(11) <= 4, superseded by the second): merged into one "**Current status (2026-12-12):**" pointer, with P(9) >= 3 not proved added (FINDINGS 201, 204, 206).
