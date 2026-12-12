# Check of the rewrite of the 129 dated annotations (2026-12-12)

One checker for the realization supervisor. Object: the uncommitted rewrite logged in `../../stale_audit/REWRITE.md`
(129 items of `../../stale_audit/APPLIED.md`, plus `stage_bounds.md`:6). Laptop only, read-only; no file other than
this one was written, and no git command that changes anything was run.

Labels: [X] checked against the cited file, FINDINGS item, git history or `figures/lower_bounds.txt`;
[L] limitation: could not be checked here.

## Method

- Tracked files (90): `git diff` (word diff) against HEAD, read in full; and `git diff --numstat aad3ce8~1` (the state
  before the annotations were added) to see the net change to the original text of each file.
- Untracked files (21: `one_more/order14`, `order14_nonlinear`, `order14_proof` to `order14_proof12`, `order15_27`,
  `order15_27b`, `order16_30`, `order16_30b`, `order17`, `order18_34/REDUCTION.md`, `moderate/explicit14`): the
  rewritten lines were read and compared with APPLIED.md and the sources. No earlier version exists to diff against [L].
- Every number, bound, FINDINGS number, date and status in the new text was compared with the FINDINGS item (full
  text), `figures/lower_bounds.txt` and its git history (versions of b7f100d, 856a901, 3c65960), the README tables,
  `stage_bounds.md`, `FUTURE_TASKS.md` and the cited notes. All backticked paths in the new text were resolved
  relative to their file with a script.

## Errors (to fix before committing)

1. **T1 correction is wrong.** `stale_audit/REWRITE.md`:14 (row T1) and :162 ("Findings while checking") changed the
   date in an annotation about a workstation rule and called the old date wrong. The supervisor's log and the project
   memory confirm the annotation's date [X]. `TEAM_RULES.md` gives no date and is correct as it stands. Delete the
   claim that the annotation was wrong; the new text needs no date.

2. **Double count of methods.** `effective_order/NOTES.md`:5, (b): "gave 54 more methods of effective order 9 and an
   11-stage method of effective order 9 for linear problems". The 54 methods include the 11-stage one (`NOTES2.md`
   Section 1.3: 54 files, the first row being `s11_p9_eff_vpcat_p9s11r20_1.txt`; FINDINGS 175: "the 11-stage method ...
   53 more methods") [X]. Correct text: "(b) The candidates of the old searches gave 54 more methods of effective order
   9, among them an 11-stage method of effective order 9 for linear problems, so S_eff^lin(9) <= 11 (FINDINGS 175,
   `NOTES2.md`, Section 1)."

3. **Ambiguous "none found" in the same pointer.** `effective_order/NOTES.md`:5, (a): "none found a method at (8, 9),
   (9, 11), (10, 13) or (10, 14)". Methods for linear problems exist at (8, 9) (FINDINGS 171, 194) and at (9, 11)
   (FINDINGS 175, from the same old runs), so read literally this contradicts (b) and FINDINGS 194. The stopped runs of
   `NOTES2.md` 1.1 were for all trees [X]. Correct text: "none found a method for all rooted trees at (8, 9), (9, 11),
   (10, 13) or (10, 14)".

4. **`seff7_search/` misdescribed.** `effective_order/README.md`:37: "`seff7/`, `seff7_search/`: searches for 7 stages at
   effective order 7, which find only confluent limits (FINDINGS 200; checked twice each, ...)". (a) FINDINGS 200 covers
   `seff7/` only; it says of `seff7_search/` "A larger, better aimed search is running". (b) `seff7_search/` imposes a
   node-gap barrier and found no candidate at all (130,683 real and 24,676 complex starts, its Section 0), not confluent
   limits. (c) `seff7_search/` and its checks `checks/seff7_search_a/`, `_b/` are untracked and have no FINDINGS item
   [X]. Correct text: two entries, "- `seff7/`: searches for 7 stages at effective order 7 find only confluent limits
   (FINDINGS 200; checked twice, `../checks/seff7_a/`, `../checks/seff7_b/`)." and "- `seff7_search/`: a larger search
   with node gaps bounded below: no candidate in 130,683 real and 24,676 complex starts (checked twice,
   `../checks/seff7_search_a/`, `../checks/seff7_search_b/`; not yet in FINDINGS)." Similarly `effective_order/lower7/NOTES.md`:12
   ("(FINDINGS 200, `../seff7/`, `../seff7_search/`)") should drop `../seff7_search/` from the FINDINGS 200 reference
   or say it is not yet in FINDINGS. If the supervisor commits `seff7_search/` with a FINDINGS item first, cite that item.

5. **Parallel results not current (FINDINGS 204).** FINDINGS 204 gives P(7) = 2 exactly and P(11) <= 3 [X]. The new
   text still states the older values:
   - `parallel/README.md`:5: "P(7) = P(8) = 2 numerically (FINDINGS 169). ... P(9) <= 3 and P(11) <= 4 with exact
     rational tableaux from truncated GBS extrapolation (FINDINGS 201), and P(p) <= ceil(p/4) for every odd p (FINDINGS
     204)." Correct text: "P(7) = 2 exactly (FINDINGS 204) and P(8) = 2 numerically (FINDINGS 169). S_dep(8) = 11, the
     least number of stages at depth 8, with numerical 11-stage methods (FINDINGS 179). P(9) <= 3 with an exact rational
     tableau from truncated GBS extrapolation (FINDINGS 201), and P(p) <= ceil(p/4) for every odd p, so P(11) <= 3
     (FINDINGS 204)."
   - `connections/NOTES.md`:16, (b): "P(7) = P(8) = 2 numerically (FINDINGS 169); P(9) <= 3 and P(11) <= 4 with exact
     tableaux (FINDINGS 201); P(p) <= ceil(p/4) for every odd p (FINDINGS 204)". Correct text: "P(7) = 2 exactly and
     P(8) = 2 numerically (FINDINGS 169, 204); P(9) <= 3 with an exact tableau (FINDINGS 201); P(p) <= ceil(p/4) for
     every odd p, so P(11) <= 3 (FINDINGS 204)".
   - `parallel/LITERATURE.md`:3: "questions (a) and (b) ... are answered numerically: P(7) = P(8) = 2 (FINDINGS 169)".
     Correct text: "questions (a) and (b) ... are answered: P(7) = 2 exactly (FINDINGS 204) and P(8) = 2 numerically
     (FINDINGS 169)."

6. **Label missing on S_dep(8) = 11.** `parallel/README.md`:5 and `parallel/NOTES.md`:5 state "S_dep(8) = 11" without
   saying that the upper bound rests on numerical methods (FINDINGS 179 is labeled [N, P]: lower bound S(8) = 11
   proved, three 11-stage methods numerical) [X]. Correct text in `parallel/NOTES.md`:5: "S_dep(8) = 11, with numerical
   11-stage methods (FINDINGS 179)"; for README see item 5.

7. **Wrong relative path.** `dirk/upper/NOTES.md`:7: "`../../README.md`" resolves to `realization/README.md`, which does
   not exist (the path was copied from the annotation). Correct: "`../../../README.md`" [X].

## Minor points (fix if convenient)

8. `growth9/NOTES.md`:5 (supervisor's record line) says "The text below is unchanged and describes the state before
   `../growth9b/`", but the Status line at :7 now states the current state ("d_9 >= 14 holds at every end (FINDINGS
   153)"). Either keep the record line and mark line 7 as the current status (e.g. start it with "**Current status:**"),
   or leave the old status line and put the current state in a pointer. Not false, but the two lines now disagree.
9. `stale_audit/REWRITE.md`, "Other dated annotations ... were left": the list omits
   `one_more/order14_24_branches/NOTES.md`:150 ("**Superseded 2026-12-11:** completeness is exact ..."), the branch
   agent's own marker in the branch-1 section. It is a record section, so leaving it is right; it should be listed.
10. `effective_order/README.md`:32-37 abbreviate check folders as "`seff7_b/`", "`seff7_search_a/`" after a full
    `../checks/...` path; they do not resolve from that file. Write the full `../checks/...` paths.

## Checked and correct [X]

- **Order 100 and the orders raised by FINDINGS 205.** From the git history of `figures/lower_bounds.txt`: FINDINGS 173
  raised orders 48-56 and 66-100; FINDINGS 205 raised exactly 37 orders within 46-48 and 64-100 (not 67, 71, 79). The
  union is 46-56 and 64-100, as written in `growth12/NOTES.md`:5. 351 at order 100, 143 at order 50 (unchanged by
  205), 78 at 32, 106 at 40, 42 at 20 (`growth11`, `nonlinear/COMPARISON.md`, `superlinear/step_two`); 30, 33, 36, 39,
  42 at orders 16-20 (`growth/PROOF.md`); N(2,4) = 18 (173), N(3,3), N(3,2), N(4,2) = 27, 20, 34 (205); "37 orders from
  order 46 on" (`growth13`).
- **6q-18 from p = 18** (`growth10/NOTES.md`:5): FINDINGS 164 states it for p = 2q >= 18; 6q-14 / 6q-15 for odd p from
  163; p = 18, 19, 21 give 36, 39, 46, matching the file.
- **Order 14 / 24 stages** (`linear/README.md`, `one_more/LEADS.md`, `order14*` pointers, `order14_24_branches`
  Summary): branch 1 excluded over Q (208, 1200 primes), A2 excluded given quoted inputs (215), I-alpha/II-beta
  excluded (213), six B-B pairs left and branch 2 claimed by ChatGPT, unchecked (215's last sentence); "seven" open
  pairs as in the branches note. `prompts/chatgpt_2026-12-09_order14_24.md` line 6 does record "its author judged that
  route unlikely to finish". `FUTURE_TASKS.md` (High) is itself out of date here (it still says std(G) is running and
  round 4 is next); not the rewrite's file, but the supervisor may want to update it.
- **Effective order** (except items 2-4): S_eff(6) = 6 with existence by interval arithmetic (194), S_eff(7) <= 8,
  S_eff(8) <= 10, S_eff(9) <= 12 [N] (171), S_eff(7) >= 8 not proved (185, 200), S_eff^lin(7) = 7, S_eff^lin(8) <= 9
  (194), S_eff^lin(9) <= 11 [N] (175), D(1..n) subgroups (172), Hankel (195), the check folders of 171, 172, 175, 185,
  194, 195, 200. `seff7_repeated/` is interim and unchecked, as written.
- **Parallel** (except items 5, 6): 179, 184 (checked three times), 197, 201, 206, 207, 214 and the subfolder names
  (`lower/` = 197, `truncgbs_check/` and `conjecture/` = 201, 207, `extrap_picard/` = 204, `p9/` = 206,
  `high_order/` = 214).
- **RKN** (`connections/NOTES.md`): floor((3p-11)/2) for 11 <= p <= 100 (196), 9 and 10 stages at orders 9 and 10 [N]
  (199).
- **Explicit 32-34:** 115 stages at order 32 (`diag32/`, 193), 122 at 33 (`explicit33/`, 203; exact nearby, 219), 131 at
  34 (`explicit34/`, 219); the paths `../../diag32/` etc. resolve from `moderate/explicit*/`; README row agrees.
- **FINDINGS 222** (`quadratic/LEADS.md`): the best constant this count can prove is 1/(3 sqrt 2) = 0.2357.
- **Other explicit and DIRK counts:** 39, 43, 47, 52, 56 at orders 18-22 (148, 149, 146, 138, 141); 88 at 28 and 107 at 31
  (156, 162); 100 and 107 at 30, 31 (README); lower bounds 36 at 18 (164), 39 at 19 (153), 33 at 17 (166), 30 at 16
  (151); DIRK 20, 23, 26, 29, 32, 36, 39 at orders 14-20 (70, 75, 79, 88, 94, 104, 125), 43 at 21 (135), 47 at 22 (139),
  order 16 25 or 26 (81), DIRK 18: lower bound 30 (58), 30 not excluded (212); DIRK lower bounds 51-72 at 26-33 and
  75-93 at 34-40, orders 12-25 unchanged (165); nonnegative coefficients: 7 and 10 stages at orders 5 and 6 (61, 73);
  order 10 needs 15 stages (41); 19 and 22 at orders 12, 13 for the caterpillar conditions (46, 63; 49, 60);
  dim F_k >= (k-2)^{3/2}/3 - 3k/4 (`superlinear/PROOF.md` Corollary 2, FINDINGS 50); 1.886 is in Corollary 2 and
  Section 7 of `quadratic/lower/NOTES.md`; "Added after the check" is in Section 9 of `dirk/upper/NOTES.md`.
- `stage_bounds.md`:6: the latest FINDINGS item cited there is 221; last commit touching it 2026-12-12.
- REWRITE.md counts (1 + 1 + 82 + 45 = 129 rows) and the spot-checked line numbers (22 of them) agree with the files.

## Question 2: record content

- **No historical text was rewritten in tracked record files** except as listed in REWRITE.md: against the state
  before the annotations (aad3ce8~1), the net change in every record file is the added pointer (plus blank lines),
  and the inline annotations of P6, P8, D20, E9, NN4, NN5, O6, R5, Q5 and in `explicit32` Section 8 and the
  `order14_24_branches` Jobs section are removed, restoring the original wording exactly (PLAN.md: +2 -0 against
  aad3ce8~1). FINDINGS.md, README.md, FUTURE_TASKS.md and all CHECK.md files are unchanged. The changes in
  `SUPERVISOR_STATE.md`, `cgpt/`, `writeup/` and `search/` in the working tree are by other sessions, not part of this
  rewrite.
- Status, result and summary lines were overwritten in class-A places as logged (e.g. the Result lines of
  `order16_31`, `order17b`, `order17c`, `explicit18two`, `explicit19two`, which now quote current lower bounds instead
  of those of 2026-12-08, and the Date line of `explicit20to22`). This follows the A/B rule as stated; see item 8 for
  the one place where it conflicts with a record line.
- **O28 (`one_more/order17_32/NOTES.md`:7), in-place correction: justified.** FINDINGS 145 (exact 35-stage order-17
  methods) was committed in 7788cd5 at 2026-12-08 16:49; the note was written on 2026-12-09 and committed in 3b2e129 at
  2026-12-09 04:02, and its first committed version says "best known method: 35, numerical". So the statement was false
  when written; FINDINGS 166 itself cites 145. The new text "best known methods: 35 stages, `../order17c/`, with exact
  methods proved to exist, FINDINGS 145" is correct.
- **D21, the seven "(Note 2026-12-11: this folder was committed ..., commit X)" lines: removal justified.** Each hash is
  the commit that added that NOTES.md (`git log --diff-filter=A`: 3c5ddf5, 3258451, 3dce18e, 1ad4dfe, 6cbb9b2, 486b764,
  9b33aae, all 2026-12-08); the information is in git, and the "To commit" lines, which are the record, are kept.
  `dirk/order14_nonlinear/NOTES.md` is now identical to its pre-annotation version.

## Question 3: the two corrections of the 2026-12-11 annotations

- **T1: wrong** (error 1). The 64-core permission is of 2026-12-09 about 21:15; the annotation was right.
- **C1: correct as a citation.** The sentence "the numerical search (task 1) was stopped at the user's request" is at
  `PLAN.md`:60 in the Phase 2 section, so "(`../PLAN.md`, Phase 2)" points to it. The annotation's "Phase 1" was not
  false in substance (the search is task 1 of the Phase 1 table, line 52), only a less precise pointer.

## Question 4: nothing lost

- Tracked files: nothing other than annotations, status lines and the logged class-A lines was removed (all removed
  text read in the word diff). No result, proof step or table row was deleted; the table of `linear/README.md` gained
  two rows.
- Untracked files [L]: the 21 untracked files cannot be diffed. Their heads (all lines up to the first section) were
  read and are coherent, the 12 `order14_proof*` pointers are identical, and no "2026-12-11" annotation remains in
  them. Whether any text further down was changed cannot be verified here; the modification times (all 07:09-07:10 on
  2026-12-12) are consistent with edits near the top only, but do not prove it.

## Not checked [L]

Workstation facts quoted from APPLIED.md (M3 log details, M10, R2, O6 jobs, M9/M11 jobs): no workstation access, as
in REWRITE.md's own list.

## Verdict

**Commit after fixes**: errors 1-7 (one wrong log entry, one double count, one ambiguous statement, one misattributed
and misdescribed folder, outdated parallel values, a missing [N] qualifier, one broken path). Items 8-10 are optional.
