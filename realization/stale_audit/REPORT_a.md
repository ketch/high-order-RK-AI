# Audit of out-of-date statements in realization/ (part a)

Date: 2026-12-11. One auditing agent; report only, no project file was changed.

Scope: Markdown files in cat10_search, cat10_theory, connections, dirk, effective_order, growth, growth9, growth9b,
growth10, growth11, growth12, growth13, growth14, growth_measure, linear, nonlinear, nonneg, order_five, order8, order9,
order10_short, order11, order12, order13, and realization/PLAN.md, realization/TEAM_RULES.md. 62 files. Method: header
and status sections read in full; bodies searched for status words, bound values and file references, and the
relevant passages read. Not every line of the long notes was read. Workstation paths were not inspected (no ssh).

Sources of the current state: README.md, stage_bounds.md, FINDINGS.md (items 1-173; "F n" below), FUTURE_TASKS.md
(2026-12-11), git log.

Categories: status (status line no longer true), bound (bound superseded by a later FINDINGS item), claim (later
corrected or refuted), plan (task settled or abandoned), number (number disagrees with current tables), ref (missing
or incomplete file reference). Priority: H = likely read as current (top status, titles, results tables); M = body
text that can mislead; L = minor, or dated clearly enough.

## Summary

78 items: status 48, bound 14, plan 6, number 6, claim 3, ref 1. By priority: H 25, M 32, L 21.

Most important:
1. dirk/: six notes still say in their title or first lines that no method exists where one was later found:
   order16 (26 stages found, F79/F81), order18 (32, F94), order20 (39, F125), order20c (order 21: 45, 43; F130/F135),
   order21 (43, F135), order22 (47, F139). Items D9, D12-D15, D17.
2. dirk/order15, order16b, order17: "no existence certificate" / "not checked independently", but existence was
   proved and checked (F75, F81, F93). Items D8, D10, D11.
3. TEAM_RULES.md:16 "The team has physical cores 48-63 only" (all 64 cores allowed since 2026-12-09; load <= ~64). T1.
4. PLAN.md ends at 2026-12-08 and reads as current: "Open: order 16 with 33 stages" (now 31, F95/F137),
   DIRK order 16 "open (25 to 27)" (now 25 or 26, F81). P1, P6, P8.
5. effective_order/README.md:3, NOTES.md:3, subgroup_BD/NOTES.md:3: "not yet checked by a second agent", but both
   were checked twice (F171, F172). E1, E3, E7.
6. growth13/NOTES.md:3 "Not checked ... Work in progress" (checked twice, F173, 856a901). G10.
7. effective_order/lower7/NOTES.md: "inputs ready for the workstation; next agent: run msolve", but the runs were
   done and OOM-killed at 32 GB and 16 GB (FUTURE_TASKS rerun table). E8.
8. linear/README.md:20 "order 15 with 27 stages (agent running, order15_27c)": no agent is running; FUTURE_TASKS
   says the next step is a decision. L1.
9. nonneg/order6/NOTES.md:8, 11, 55: s_+(6) "9 or 10", "= 10 not proved", "(C) is open"; proved = 10 (F73). NN1.
10. dirk/LEADS.md:28: Zhang's explicit methods (26, 34, 51 at orders 14, 16, 20) "have fewer stages than our
    constructions (29, 37, 55)"; ours are now 25, 31, 47 (README). D1. Also growth/PROOF.md theorem table at the top
    (G1) and order11/NOTES.md:3 "not yet checked" (O1).

## PLAN.md and TEAM_RULES.md

PLAN.md last changed 2026-12-08 (d0216b0). No entries after that date (none for growth9-growth14, growth_measure,
effective order, parallel methods, the 2026-12-09 connections survey, the order 16-18 lower bounds, later DIRK bounds).

| # | file:line | stale text | current (source) | cat. | pri. | suggested fix |
|---|---|---|---|---|---|---|
| P1 | PLAN.md:1-3 | whole file presented as the plan; last section 2026-12-08 | later results F150-173; open tasks FUTURE_TASKS.md (2026-12-11) | status | H | After line 3: "As of 2026-12-11 this is a record up to 2026-12-08. Current bounds: stage_bounds.md; open tasks: FUTURE_TASKS.md." |
| P2 | PLAN.md:91 | "at least 5q-11 ... 5q-8 (22 at order 13, 24 at order 14)" | superseded from order 16: 30 (F151), 33 at 17 (F166), 36 at 18 (F164), 6q-18 / 6q-14, 6q-15 (F163), F161, F173 | bound | M | Append "(improved from order 16 on: F151, 153, 160, 161, 163, 164, 166, 173)" |
| P3 | PLAN.md:95 | "Growth by exactly two is excluded twice in a row from degree 14" | from degree 9 (F160); d_(k+2) >= d_k+7 from k = 37 (F173) | bound | L | Append the later items |
| P4 | PLAN.md:97 | DIRK "at least 5q-15 ... 5q-12" | better from order 26 on (F157, F165) | bound | L | Append "(better from order 26: F157, F165)" |
| P5 | PLAN.md:97 | DIRK "orders 19 and 20 with 37 and 41 stages" | 36 (F104), 39 (F125) | bound | M | Append "(later 36 and 39)" |
| P6 | PLAN.md:97 | DIRK "Order 16 ... open for nonlinear problems (25 to 27)" | 26 stages, existence proved; minimum 25 or 26 (F79, F81) | bound | H | Replace "(25 to 27)" by "(25 or 26, F81)" |
| P7 | PLAN.md:99 | "30, 37, 41, 45, 49 stages at orders 15, 17, 18, 19, 20" | 28, 35, 39, 43, 47, existence proved (F82, F145, F148, F149, F146) | bound | M | Append current counts |
| P8 | PLAN.md:99 | "Open: order 16 with 33 stages." | 31 stages, existence proved (F95, F137); lower bound 30 (F151) | status | H | Replace by current state |
| P9 | PLAN.md:101 | "In progress: order 14 with 24 stages (one_more/order14/) (paused)." | open; active work in one_more/order14_24_branches/, order14_24_finish/, cgpt/order14-24/; ChatGPT round 4 next (FUTURE_TASKS, High) | status | M | "Open; state in FUTURE_TASKS.md" |
| P10 | PLAN.md:44 | "Orders 11 and above are open." (2026-12-07 answer) | equal counts settled at 11 (F42), 12 (F63, F67), 13 (F60, F71); open from 14 (stage_bounds.md, note ¶) | status | L | Append "(later settled at 11-13)" |
| T1 | TEAM_RULES.md:16 | "The team has physical cores 48-63 only" | all 64 cores since 2026-12-09 (SUPERVISOR_STATE.md:110; memory note); keep total load <= ~64 (project CLAUDE.md, 2026-12-10) | status | H | "Cores are assigned by the supervisor in each task; keep the machine's load at or below about 64 processes." |

The 25% laptop limit in TEAM_RULES.md is stricter than CLAUDE.md, but no source changes it; not flagged.

## cat10_search

No Markdown files.

## cat10_theory (2026-12-07)

| # | file:line | stale text | current (source) | cat. | pri. | suggested fix |
|---|---|---|---|---|---|---|
| C1 | CONSTRAINTS.md:1-4 | "for the numerical searcher ... please report it at once" | search stopped, not used (PLAN.md:74); Theorem 1 holds (F41); hand proof order10_short/PROOF.md | plan | L | Add "2026-12-07: search stopped; kept as a record." |

NOTES.md: nothing stale.

## connections (NOTES.md 2026-12-09, CONNECTIONS.md 2026-12-08)

| # | file:line | stale text | current (source) | cat. | pri. | suggested fix |
|---|---|---|---|---|---|---|
| X1 | NOTES.md:446 and :488 | "Then search numerically for effective order 6 with 6 or 7 stages and effective order 7 with 7 or 8"; open problem 1, "First step: numerical search at p = 6, 7" | done: S_eff(6) = 6, S_eff(7) <= 8, (8,10), (9,12) [N] (F171), subgroups S_n (F172); effective_order/ | plan | M | Add "(Done 2026-12-10: F171, F172, ../effective_order/)" |
| X2 | NOTES.md:491-498 | open problem 2: "read Norsett-Simonsen 1989 and Jackson-Norsett 1995; search for 9-stage order 7 at depth 7 and 11-stage order 8 at depth 8" | papers read (parallel/LITERATURE.md, 96a0272); 9-stage order 7 depth 7 on 2 processors found, order 8 depth 8 with 13 and 15 stages, 11 not found (F169) | plan | M | Add "(Done 2026-12-09: F169, ../parallel/)" |
| X3 | NOTES.md:37, :402 | "P(5) = 2 ...; P(6) = 2 numerically" | also P(7) = P(8) = 2 numerically (F169) | number | L | Append |
| X4 | NOTES.md:499 | RKN, "First step: ..." | realization/rkn/ started (4311b89; LITERATURE.md, 96a0272) | plan | L | Add pointer to ../rkn/ |
| X5 | NOTES.md:336-337 | "refers to realization/order10_short/ for other fields of characteristic 0 (not checked by me or the checkers)" | order10_short checked (checks/order10_short/CHECK_ORDER10_SHORT.md); also cat10_theory with CHECK_CAT10.md (F41) | claim | M | Replace parenthetical by "(checked independently, F41)" |
| X6 | NOTES.md:604-620 | Section 9 "Papers to ask the user for", items 1-5 | obtained and read 2026-12-09: parallel/LITERATURE.md (Norsett-Simonsen, Iserles-Norsett, Jackson-Norsett, Kiehl), effective_order/LITERATURE.md (Butcher 1969), rkn/LITERATURE.md (Sommeijer 1993); checked in checks/literature_a/CHECK.md (96a0272) | status | M | Add "(Items 1-5 obtained and read 2026-12-09)" |

CONNECTIONS.md: nothing stale.

## dirk (2026-12-08; lower3 and order17_28 2026-12-09)

| # | file:line | stale text | current (source) | cat. | pri. | suggested fix |
|---|---|---|---|---|---|---|
| D1 | LEADS.md:28 | Zhang's explicit table "(26 at 14, 34 at 16, 51 at 20) has fewer stages than our constructions there (29, 37, 55)" | ours: 25, 31, 47 (README; F74, F137, F146) | number | H | Append "(Superseded: 25, 31, 47, README)" |
| D2 | LEADS.md:4, questions 1-5, leads 2, 3, 7 | "Everything under Leads is unchecked" | lead 2 proved (F58); leads 3 and 7 proved (F57, upper/NOTES.md); questions answered in F58, F70, F75, F157, F165 | status | M | Add a dated pointer under the title |
| D3 | LEADS.md:26 | "(*) ... real minimum at order 10 is 11, rational 12. This has to be clarified." | Zhang's real 11-stage order-10 DIRK rebuilt, all 1205 trees hold numerically (F59) | status | L | Add pointer |
| D4 | lower/NOTES.md:228 | "[O] p = 14: 20 or 21; p = 15: 23 or 24" | 20 (F70) and 23 (F75) | status | M | Mark as answered |
| D5 | lower/NOTES.md:11, :19 | Thm 11 as the bound; "For p = 21..40: 38 40 43 45 48 50 53 ..." | from order 26 on: 51, 55, 57, 60, 63, 66, 69, 72 at 26-33, 75-93 at 34-40 (F165; dirk/lower3/dirk_bounds.txt) | bound | M | Add "(improved from order 26: F157, F165)" |
| D6 | lower2/NOTES.md:12 (status table) | "Better DIRK bounds from order 34 on: 71, 75, 77, 80, 83, 87, 89" | 75, 78, 81, 84, 87, 90, 93 at 34-40 and better from 26 (F165, lower3/) | bound | H | Add "(superseded by ../lower3/, F165)" |
| D7 | lower2/NOTES.md:17 | "The bounds for orders 12 to 33 do not change." | orders 26-33 improved (F165) | bound | M | Same note |
| D8 | order14/NOTES.md:11 | "Whether order 14 for all rooted trees needs 20 or 21 stages is open." | 20 (F70, order14_nonlinear/) | status | H | Append "(answered: 20, F70)" |
| D9 | order15/NOTES.md:3, :9 | "Not checked independently; there is no existence certificate yet."; "23 is the minimum once existence is certified" | existence proved, checks/dirk_order15/CHECK.md (F75); line 4 already says so | status | H | Delete or strike the line-3 clause |
| D10 | order16/NOTES.md:1, :3, :11, :13, :63 | title "all trees: open"; "no method found with 25 or 26 stages"; "(16,26) was not studied"; "Next: ..." | 26 stages found, existence proved (order16b/, F79, F81, checks/dirk_order16/CHECK.md); minimum 25 or 26 | status | H | Dated note after title |
| D11 | order16b/NOTES.md:3 | "There is no existence certificate, and nothing here was checked independently." | existence proved by an independent checker (F81, checks/dirk_order16/CHECK.md) | status | H | Correct line 3 |
| D12 | order17/NOTES.md:3 | "There is no existence certificate, and nothing here was checked independently." | existence proved (F93, checks/dirk_order17/CHECK.md) | status | H | Correct line 3 |
| D13 | order18/NOTES.md:1, :7, :14 | title "all trees open (four equations missing)"; "No method of order 18 has been built yet."; "Running: tmp/pipe2.sh ..." | 32-stage methods found (order18b/, F94); jobs finished (order18b/NOTES.md:7) | status | H | Dated note after title |
| D14 | order20/NOTES.md:3, :153 | "39 stages at order 20: no method yet"; "Running at the time of writing: yj4..yj8, lin39, pipe_pa..pd" | 39 found (order20c/, F125) | status | H | Dated note |
| D15 | order20c/NOTES.md:1, :18 | title "order 21 with 44 stages (linear problems solved, ten tree equations open)"; "Order 21: no method yet ... Next steps: Section 9" | order 21: 45 (order21/, F130), then 43 (order21b/, F135) | status | H | Dated note |
| D16 | order21/NOTES.md:1, :21 | title "43 stages: both halves solved, join in work"; "43 stages: no method yet" | 43 found (order21b/, F135) | status | H | Dated note |
| D17 | order21b/NOTES.md:1, :83, :106 | title "order 22 with 47 stages: first steps"; "In work: tmp/oe.jl ..."; "all nine jobs running" | 47 found (order22b/, F139) | status | M | Dated note |
| D18 | order22/NOTES.md:7 | "No method of order 22 for all trees yet." | 47 found (order22b/, F139) | status | H | Dated note |
| D19 | upper/NOTES.md:12, :113 | "at most p^2/8 + 17p/8 stages" | p^2/8 + 15p/8 (shorter proof in checks/dirk_upper/CHECK.md; F57); line 3 mentions it | number | L | Add "(15p/8 in the check, F57)" |
| D20 | upper/NOTES.md:184 | "Our nonlinear DIRK counts (19, 21, 25, 28, 32, 35, 39, 43, 47, 51) are not below these [Zhang's explicit counts]" | best DIRK methods now 20, 23, 26, 29, 32, 36, 39 at orders 14-20 (README) | number | L | Add "(construction of this note; best methods: README)" |
| D21 | order14:118, order14_nonlinear:103, order15:83, order16:90, order16b:155, order17:92, order18:112 | "**To commit:** ..." | these folders are committed (git log) | status | L | Replace by "Committed (2026-12-08)." or delete |

Nothing stale found in lower3, order17_28 (28 or 29 matches F167), order18b ("30, 31 or 32" matches README), order22b,
order14_nonlinear (other than D21). File references to scripts in sibling folders and to workstation-only files
(pools/, pids.txt) are stated as such; not flagged.

## effective_order (README, NOTES 2026-12-10; lower7 untracked)

| # | file:line | stale text | current (source) | cat. | pri. | suggested fix |
|---|---|---|---|---|---|---|
| E1 | README.md:3 | "NOTES.md (2026-12-09/10, not yet checked by a second agent)" | checked twice: checks/effective_order_a/, _b/ (F171, 6b25f8d) | status | H | Correct |
| E2 | README.md:19-28 | files list | omits subgroup_BD/ (F172) and lower7/ | ref | L | Add both |
| E3 | NOTES.md:3 | "Not yet checked by a second agent." | checked twice (F171) | status | H | Correct |
| E4 | NOTES.md:247, :303-308 | "(10, 13), (10, 14) ... started 2026-12-10 ... running"; "At the time of writing, searches run for ..." | F171 (2026-12-10) reports no p = 10 result; the outcome of these runs is not recorded in any file I read (workstation not inspected) | status | M | After the supervisor confirms: "(ended; no result recorded)" |
| E5 | NOTES.md:310-313 | next step 1, Groebner bases for S_eff(7) >= 8 | pursued in lower7/ (2026-12-11); msolve OOM at 32 GB and 16 GB (FUTURE_TASKS Medium item and rerun table) | plan | M | Add pointer |
| E6 | NOTES.md:244 | "(9,12) ... 1 of 4 refined; 4 pending" | not followed up in the notes | status | L | Mark as the state of 2026-12-10 |
| E7 | subgroup_BD/NOTES.md:3 | "Not yet checked by a second agent." | checked twice: checks/subgroup_BD_a/, _b/ (F172, 9cbd084); the body (lines 47-49, 334) already cites both checks | status | H | Correct |
| E8 | lower7/NOTES.md:16-18 (summary), :95-101 (Section 3) | "inputs are ready for the workstation"; "next agent: msolve -g 1 elim_s7_p7_d1.ms, then elim_s7_p7.ms; run the positive controls" | done 2026-12-11: elim_s7_p7_d1.ms and control elim_s6_p6.ms OOM-killed at 32 GB (9 min) and 16 GB (14 min); reformulate first (FUTURE_TASKS) | status | H | Dated line at top. Folder is untracked. |
| E9 | LITERATURE.md:101-103 | "does S_eff(6) = 6? ... whether 6 suffice is open" | S_eff(6) = 6 numerically (F171) | status | M | Append "(yes, numerically: F171)" |

## growth series (growth 2026-12-07; growth9-12 2026-12-08/09; growth13 2026-12-10; growth14 untracked)

| # | file:line | stale text | current (source) | cat. | pri. | suggested fix |
|---|---|---|---|---|---|---|
| G1 | growth/PROOF.md:3-14 | theorem table: 29, 32, 34, 37, 39 at orders 16-20 | 30 (F151), 33 (F166), 36 (F164), 39 (F153), 42 (F163); README | bound | H | After line 3: "Superseded from order 16 on (F151, 153, 160, 161, 163, 164, 166, 173); current values in stage_bounds.md" |
| G2 | growth9/NOTES.md:7-8, :16-17 | "Status: d_9 >= 14 is OPEN in general ... general lower bounds do not change yet"; O1, O2 "open" | proved in growth9b (F153); line 5 says so, line 7 contradicts | status | M | Prefix line 7 with "(at writing; superseded, see above)" |
| G3 | growth10/NOTES.md:16 | "6q-19 ... 6q-16, one more if q is odd" | 6q-18 / 6q-14, 6q-15 (F163); more from 32 (F161) and 48 (F173) | bound | M | Add later items |
| G4 | growth10/NOTES.md:17, :226 | "Open: d_10 >= 17 (b)" | proved, growth12 Theorem 1 (F163) | status | M | Add "(proved: growth12, F163)" |
| G5 | growth10/NOTES.md:222 | "If m1 = 7, then ..." (unchecked Section 9) | growth11/NOTES.md:10: m1 = 7 is false for functionals | claim | M | Add pointer |
| G6 | growth11/NOTES.md:9 | "141 at order 50, 340 at order 100" | 143 at 50, 349 at 100 (F173) | bound | M | Append "(later 143, 349: F173)" |
| G7 | growth11/NOTES.md:11, :138 | "Open: ... (b), d_10 >= 17" | proved (growth12, F163) | status | M | Mark as answered |
| G8 | growth12/NOTES.md:10 | "No change at the other orders up to 100." | F173 raised orders 48-56 and 66-100 | bound | L | Append "(later F173)" |
| G9 | growth13/NOTES.md:3 | "Not checked ... Work in progress: this file is written as the work goes on." | checked twice (checks/growth13_a/, growth13_b/), committed 856a901 (F173); line 26 already mentions the checks | status | H | Correct |
| G10 | growth13/NOTES.md:29 | "Already known before this file, and not noted in FUTURE_TASKS" | FUTURE_TASKS (2026-12-11, High item 2) now notes it | status | L | Drop the clause |
| G11 | growth13/NOTES.md:85 | Section 3, "What remains (for the next agent)" | taken up in growth14 (H1, unchecked; FUTURE_TASKS Medium) | plan | L | Add pointer to ../growth14/ |

growth9b, growth14, growth_measure: nothing stale found.

## linear (README 2026-12-09)

| # | file:line | stale text | current (source) | cat. | pri. | suggested fix |
|---|---|---|---|---|---|---|
| L1 | README.md:20 | "order 15 with 27 stages (agent running, ../one_more/order15_27c/)" | a mod-31 tableau exists, none of 32 lifts mod 31^2 (unchecked); next: decide between exclusion and search (FUTURE_TASKS, High) | status | H | Replace "agent running" by the FUTURE_TASKS state |
| L2 | README.md:19 | "order 14 with 24 stages (ChatGPT, cgpt/order14-24/, partial)" | also one_more/order14_24_branches/, order14_24_finish/; ChatGPT round 4 next (FUTURE_TASKS) | status | M | Add the folders |
| L3 | README.md:11-13 | list of lower-bound items ends at 166 | add 150, 173 | status | L | Add |

## nonlinear (PROOF, COMPARISON, LEADS 2026-12-07/08)

| # | file:line | stale text | current (source) | cat. | pri. | suggested fix |
|---|---|---|---|---|---|---|
| N1 | COMPARISON.md:32, :37 | "here" 39 at p = 20, 89 at 40, 267 at 100 | 42 (F163), 106 (F161), 349 (F173); stage_bounds.md note ¶ | number | M | Add "(as of 2026-12-07; now 42, 106, 349)" |
| N2 | COMPARISON.md:44 | "Better constructions are being worked out in build/." | done: build/NOTES.md, PROOF.md (F55, F56) | status | L | "were worked out in build/ (F55, F56)" |
| N3 | LEADS.md:9 | "about 0.85 p^{3/2}. Rough counts: 100 stages at p = 20, 190 at 30, 290 at 40" | (2/3)p^{3/2} + 4p proved (F55); built 55, 111, 180 (build/NOTES.md:13); best methods 47 at 20 (README); answered in build/NOTES.md:166 | claim | L | Add "Answered in build/NOTES.md Section 7" |
| N4 | build/NOTES.md:13 | "Examples: 22 stages at order 12, ... 55 at 20, ..." | counts of this construction; F56 lists one-stage improvements; README has far better methods | number | L | Add "(counts of this construction, not the best known)" |

Also: build/tmp/sec6.md is a template with placeholders (@@DN@@, @@TABLE@@), not a note. Not counted.

## nonneg (2026-12-08)

| # | file:line | stale text | current (source) | cat. | pri. | suggested fix |
|---|---|---|---|---|---|---|
| NN1 | order6/NOTES.md:8, :11, :55 | "s_+(6) >= 9, so s_+(6) is 9 or 10"; "s_+(6) = 10 | C, not proved"; "(C) is open" | s_+(6) = 10 proved (order6b/, checks/nonneg_order6b/CHECK.md; F73) | status | H | After line 3: "Superseded: s_+(6) = 10 (F73)" |
| NN2 | order6/NOTES.md:3 | "four of the six patterns ... (not checked by anyone else)" | all six excluded in order6b, checked (F73) | status | M | Same note |
| NN3 | structure/NOTES.md:14, :98, :107-108 | Thm 7 "s_+(6) >= 8"; "Open splittings" at s = 8, 9 | >= 9 (F69), = 10 (F73) | bound | M | Add "(later = 10, F73)" |
| NN4 | construct/NOTES.md:148 | "So s_+(6) = 10 is plausible [Conj]" | proved (F73) | status | M | Add "(proved, F73)" |
| NN5 | LEADS.md:34 | "Open: order 5. Is there an explicit method of order 5 with gamma > 0?" | yes: 7-stage rational method, 0.385 < gamma < 0.495 (F61(a); structure/NOTES.md Prop. 5); line 32 already says "Order 5 is possible" | status | M | Mark as answered |

## order_five, order8 to order13 (2026-12-07)

| # | file:line | stale text | current (source) | cat. | pri. | suggested fix |
|---|---|---|---|---|---|---|
| O1 | order11/NOTES.md:3 | "PROOF.md (by hand, complete, not yet checked by anyone else)" | checked: checks/order11/CHECK_ORDER11.md (F42); PROOF.md:3 says so | status | H | Correct |
| O2 | order11/SHARED.md:3 | "not yet checked by anyone else" | checked with PROOF.md (F42) | status | M | Correct |
| O3 | order8/SHARED.md:3 | "Not yet checked by anyone else." | order8/PROOF.md checked: checks/order8/CHECK_ORDER8.md (F39) | status | M | Correct |
| O4 | order9/SHARED.md:3 | "[P] proved here (by hand, not yet checked by anyone else)" | Lemmas A, B are Lemmas 2-4 of order9/PROOF.md (order10_short/PROOF.md:3), checked in checks/order9/CHECK_ORDER9.md (F40) | status | M | Correct |
| O5 | order12/README.md:37-41 | "## Open": order 14 with 22 stages; whether 19 stages suffice at order 12 ("Zhang states a 20-stage method"); whether dim F_k - k is unbounded | order 14 needs >= 24 (F49), 24 or 25 (F74); 19 suffice, linear (F63) and classical (F67); unbounded (F50) | status | M | Add "(all answered: F49, F50, F63, F67)" |
| O6 | order11/PROOF.md:132 | "I know of nothing on sharpness at p = 12 and above" | sharp at 12 (F63, F67) and 13 (F60, F71) | status | L | Append |
| O7 | order12/NOTES.md:1, :6 | title "is Cat(12,18) empty?"; "The known bound is n >= 18" | yes (README.md, PROOF_H0.md; F46) | status | L | Add the answer |

order_five/NOTE.md, order8/PROOF.md, order9/PROOF.md, order10_short/PROOF.md, order12/PROOF_H0.md, order13/PROOF.md:
nothing stale (order12/README.md and order13/PROOF.md already carry "Superseded" notes for their bounds).
