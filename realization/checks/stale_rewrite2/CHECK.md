# Check of the second pass of the documentation rewrite (2026-12-12)

One checker for the realization supervisor. Object: the uncommitted edits logged in `../../stale_audit/REWRITE.md`,
section "Second pass (2026-12-12)", in FUTURE_TASKS.md, REWRITE.md and the 18 notes listed there. Laptop only,
read-only; no file other than this one was written, and no git command that changes anything was run. Removals of
core and PID mentions by the concurrent agent (e.g. the PID/core columns of `parallel/NOTES2.md` Section 8) were
ignored.

Labels: [X] checked against the cited FINDINGS item (full text), check report or file; [L] limitation, could not be
checked here.

## Method

- `git diff --word-diff` against HEAD for every tracked file (the diffs contain both passes, since neither is
  committed); every added or changed sentence was read and compared with its source. REWRITE.md is untracked: its
  second-pass section was read in full.
- FINDINGS 153, 168, 169, 176, 178, 179, 180, 182, 187, 188, 192-197, 200, 201, 204-208, 210, 211, 213-215 read in
  full; `checks/growth_measure_a/CHECK.md` (Sections A, E), `checks/growth_measure_b/CHECK.md` (4a, item 3),
  `checks/relaxed_games_a/CHECK.md` (caveat and its own 2026-12-11 correction), `growth9b/NOTES.md`,
  `one_more/order14_24_round5_runs/NOTES.md` (all of it), `diag32/NOTES.md`, `effective_order/NOTES2.md` Section 1,
  `effective_order/seff7_search/NOTES.md` Section 0, `checks/zhang_review_a/CHECK.md` (lines 181-183, 227),
  `SUPERVISOR_STATE.md` (lines 8-16, 375-379).
- All backticked paths in the added lines of the tracked files were resolved with a script (relative to the file and
  to the root). Unresolved: `growth14_b/` in FUTURE_TASKS (the usual abbreviation after a full `realization/checks/...`
  path, as in FINDINGS), `pids.txt` and `run.sh` (workstation files), and Zhang's repository path in
  `dirk/lower/NOTES.md`; all as intended.

## Errors (to fix before committing)

1. **False current-status statement in `effective_order/lower7/NOTES.md`:12.** The pointer (relabeled "Current
   status (2026-12-12)" in this rewrite, text carried over from the annotation) says: "The rerun table of
   `../../../FUTURE_TASKS.md` lists only the first two". The rerun table lists all four runs and checker B's sliced
   (5, 5) control: FUTURE_TASKS.md lines 91-93 (lines 82-84 at HEAD; the row for `elim_s7_p7.ms` and
   `elim_s7_p7_lin.ms` was added in 08c9d3d, 2026-12-11 13:49) [X]. Correct text: "The rerun table of
   `../../../FUTURE_TASKS.md` lists all four runs and checker B's sliced (5, 5) control; caps also in
   `../../SUPERVISOR_STATE.md`."

2. **A step of the scope argument was dropped in `lift_play7/NOTES.md`, Summary item 1 (lines 23-30).** The old text
   gave the reason why the tableau-end bounds do not carry over to plays of the game: "(they use lem:opening with
   p >= 8, the weights b and minimality)" (HEAD line 21; source `../checks/relaxed_games_a/CHECK.md`, caveat after its
   item list). The rewrite removed it with the false statements around it, and no other place in `lift_play7/` or
   `relaxed_games/` now gives this reason (grep for "minimality", "lem:opening", "weights b") [X]. The reason is
   still true and is why "for game plays only d_4 >= 4 is proved". Correct text, after "the general bounds from k = 5
   on.": "These tableau-end bounds use lem:opening with p >= 8, the weights b and minimality, so they are not shown for
   all plays of the game (`../checks/relaxed_games_a/CHECK.md`, caveat)."

## Minor points (fix if convenient)

3. **Label placement on Claim D.** `FUTURE_TASKS.md`:50 and `growth14/NOTES.md`:14: "H1 follows from Claim D [H]"
   can be read as if the implication were a hypothesis. FINDINGS 210: Claim D is [H], the implication is [P]. Text:
   "Claim D [H] implies H1 [P]".
4. **A PID added to prose.** `certified_numerics/NOTES.md`:18 (new pointer): "The job listed in Section 10 as still
   running (PID 727348) was stopped ...". The common rules of 2026-12-12 keep PIDs out of prose documents; drop
   "(PID 727348)" (Section 10 identifies the job).
5. **Round-5 runs in FUTURE_TASKS.md:19-25 not marked as unchecked.** The summary of
   `one_more/order14_24_round5_runs/NOTES.md` is accurate [X] (600 primes; 177 and 26 fibres exact; ~3,870 fibres
   for Ib, 150-250 core-hours [H]; II-beta/II-beta fits fail up to 2,070 points; three msolve chart-0/0 runs
   oom-killed at 30 GB), but that note is an interim agent note that nobody has checked; add "unchecked" after
   "(interim, 2026-12-12 morning". Also, the three msolve runs killed at their 30 GB caps are not in the rerun table
   of FUTURE_TASKS.md (the round-5 note calls them candidates for that list; project rule on memory-capped
   failures). The supervisor decides.
6. **Line reference.** REWRITE.md, second-pass table, row `certified_numerics/NOTES.md`:479: "`SUPERVISOR_STATE.md`:378"
   - the "~06:30" entry is at line 375 and the PID sentence at line 379 of the current file (the file is being edited
   by others, so a section reference is safer).

## Checked and correct [X]

**(1) In-place corrections in `lift_play7/NOTES.md`, `relaxed_games/NOTES.md`, `relaxed_games/NOTES2.md`.**
- Tableau ends with distinct nodes: d_4..d_8 >= 4, 5, 7, 9, 11, i.e. d_4 >= 4 by lem:opening and the general bounds
  from k = 5 on; d_5 >= 6, d_6 >= 8, d_7 >= 10, d_8 >= 12 not proved (Lemma 2 of `growth/PROOF.md` needs k >= 5):
  FINDINGS 176, 182, 188; `growth_measure_a` Section E (lines 211-228), `growth_measure_b` item 3 (lines 150-164).
- Game plays: only d_4 >= 4 (growth_measure_b Section 4a) beyond d_k >= k - 1 (the u-only relaxed game,
  `relaxed_games_a` caveat; FINDINGS 176, 182). F_q evidence (no d_4 <= 3 over F_11, F_13; no d_5 <= 5 over F_13;
  no d_7 <= 9 in about 245,000 plays) quoted correctly.
- NOTES2: bounds 9, 11, 14, 16, 18 at k = 7..11 for tableau ends (d_9 >= 14 from `growth9b/NOTES.md`, Theorem 1,
  FINDINGS 153; then growth by two), gaps 10-9, 13-11, 16-14, 20-16 = 1, 2, 2, 4 at k = 7..10; the same figures are in
  `relaxed_games_a/CHECK.md`'s own correction. Table header, "Conclusion for A2" and "Sources of the proved bounds"
  agree with this.
- The plays: d_7 <= 10, d_8 <= 13 over Q, d_9 <= 16, d_10 <= 20 over real quadratic fields (FINDINGS 176); "attain no
  proved lower bound" (176). The A1 explanation in the NOTES2 pointer (one polynomial condition on the state after
  stage 10, independent of stage 11) matches the removed "Superseded" paragraph and FINDINGS 176. H1' false, H1'' and
  H1 false in the free-reuse relaxation (182).
- Sections 6 and 7 (gaps 1, 2 at k = 7, 8; open: d_5 in {5, 6}, d_8 in {11, 12, 13}; k = 9, 10 tableau-end bounds 14,
  16) are correct. No "proved 10/12" statement remains in the three files (grep).

**(2) FUTURE_TASKS.md.**
- Order 14 / 24 stages: branch 1 over Q (208); A2 three subcases given quoted inputs, (c) checked once (215); I-alpha/
  II-beta excluded (213); the six open B-B pairs listed exactly as in 213; branch 2 claimed by ChatGPT, unchecked
  (215). Round-5 runs: see item 5.
- H1: statement (187); open for kappa >= 2, kappa = 1 is growth10 Lemma 5, paused by the user (210); cap
  x <= kappa(kappa+1), Theorem 11, (5,3)/(7,4) reduction, early down stages (205); Lemma I false, Lemma M rules out the
  free-reuse kill paths (192); Claim D, T1(3) local form false, T1k(3) open (210); k = 32 and 357 at order 100 as in
  187; model+ and 154,000 spaces (187). Nothing of the old entry is lost except the superseded "unchecked" and
  "Caution" text.
- Parallel: P(7) = 2 exactly and P(p) <= ceil(p/4) for odd p (204); P(8) = 2, S_dep(8) = 11 numerically (169, 179);
  P(9) <= 3 exact (201); P(9) >= 3 not proved (206); p = 12 undecided (207); 168, 169 for lower bounds.

**(3) The seven errors and three minor points of `../stale_rewrite/CHECK.md`.** All applied as stated: T1 (REWRITE.md
lines 14 and 162, matching `SUPERVISOR_STATE.md`:14 in the section of 2026-12-09); `effective_order/NOTES.md`:5 (a)
"for all rooted trees", (b) 54 methods including the 11-stage one (`NOTES2.md` 1.3); `seff7/` and `seff7_search/`
split in `effective_order/README.md`:37-38 (130,683 real and 24,676 complex starts as in `seff7_search/NOTES.md`
Section 0; no FINDINGS item mentions `seff7_search/` other than 200's "is running", so "not yet in FINDINGS" is right)
and in `lower7/NOTES.md`:12; P(7) = 2 exactly, P(11) <= 3 in `parallel/README.md`:5, `connections/NOTES.md`:16,
`parallel/LITERATURE.md`:3; the [N] qualifier on S_dep(8) = 11 in `parallel/README.md` and `parallel/NOTES.md`:5;
`../../../README.md` in `dirk/upper/NOTES.md`:7 resolves to the root README; growth9 record line and "Current status"
line agree; `order14_24_branches/NOTES.md`:150 listed; full check paths in `effective_order/README.md`.

**(4) recipe_enum, certified_numerics, dirk/lower and the other pointers.**
- `recipe_enum/NOTES.md`:273-276: c40 started at 06:01 and found its first zero after 4,274 s, i.e. 07:12:14; 231
  zeros; two 115-stage methods, checked twice (`diag32/NOTES.md` table and line 26; FINDINGS 193). The pointer at :7
  and the deletion of "Work in progress" (FINDINGS 181, checked twice) are right. [L] The recipe_enum Log says the
  first Z32s processes started at 05:55 on cores 10, 12, 14, 44; if c12 or c14 started then, their first zeros
  (4,543 s, 4,613 s) came at about 07:11-07:12. "The first ... of process c40" follows `diag32/NOTES.md`; "about
  07:12" is right within a minute either way.
- `certified_numerics/NOTES.md`: the stop at about 06:30 and "nothing depended on it" (`SUPERVISOR_STATE.md`:375-379);
  FINDINGS 178; deletion of "Not checked by anyone else" (checked twice, lines 13-16). See item 4.
- `dirk/lower/NOTES.md`:97: Zhang's real 13-stage order-11 DIRK was committed 2026-11-29, before the note (2026-12-08),
  so the old text was false when written (`checks/zhang_review_a/CHECK.md` lines 181-183, 227); FINDINGS 211 lists this
  correction. The pointer at :6 (orders 14, 15: 20, 23; FINDINGS 70, 75, 157, 165) was checked in the first pass.
- `growth14/NOTES.md` pointer (192, 205, 210; except item 3); the note of 2026-12-11 at :97 is true and was rightly
  left. `effective_order/NOTES.md` (d): Butcher and Sanz-Serna (1996) is read, `LITERATURE.md` top. `parallel/NOTES2.md`
  pointer: 201, 204 (P(11) <= 3, P(15) <= 4, P(7) = 2, S_dep(9) <= 21), 206. `parallel/README.md`: 197, 214.
  `connections/NOTES.md`: 171, 175, 180, 185, 194, 196, 199, 200, 201, 204, 214.

**(5) Nothing else lost.** Every removed passage in the 18 notes and FUTURE_TASKS.md was read. Apart from item 2, the
removed text is either a false statement now corrected, a dated wrapper whose content is in the new pointer, or
superseded run status (FUTURE_TASKS: std(G) running, `order14_24_finish/` [M] results now superseded by FINDINGS 215,
round-4 "Next"). No table row, proof or result was deleted; table headers changed only in `relaxed_games/NOTES2.md`
(label of the bound column).

## Verdict

**Commit after fixes**: error 1 (one false current-status sentence) and error 2 (restore one sentence of the scope
argument). Items 3-6 are optional.
