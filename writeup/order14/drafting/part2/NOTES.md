# Part 2 of the order-14 note: drafting notes

Date: 2026-12-14. Drafter: AI agent (Claude), for the realization supervisor. Not peer reviewed.

## Files

- `../../sections/sec3_ab.tex`: Section "A--B pairs" (`sec:ab`), README Sections 2-5.
- `../../sections/sec4_aa_ranks.tex`: Section "A--A pairs: ranks and endpoint cases" (`sec:aa-ranks`), README
  Sections 6-8 and branch 1.
- `checks.md`: every displayed formula and number, where it was verified and how.
- `symbols.md`: all symbols, their README names, clashes to resolve.
- `refs.bib`: proposed entry `ChatGPTo14` (ChatGPT's working notes); `test_stub.bib` is a compile stub only.
- `check_code/chk1.py`..`chk7.py`, `check_code.log`: quick sympy checks run while drafting (laptop, seconds).
- `test.tex`, `test.pdf`, `compile.log`: compile test (16 pages including title and abstract; section 3 about
  6 pages, section 4 about 9.5 pages).

## Status of statements (labels as in the project)

All mathematical content is quoted from ChatGPT's README and the check folders; nothing new is claimed except
the small rearrangements listed in the final report. Hand arguments [P] are written out in full; computations [X]
are stated as lemmas with what was computed and the check folders. No statement used as a proof rests on a
computation modulo a prime without lifting: the Macaulay certificates (full rank mod p => nonzero integer minor),
the degree-one place lemma (Hensel), and the branch-1 properness argument (dimension bound over Z_(p)) are the
three lifting mechanisms used.

## Open points for the supervisor

See the final report (departures, clashes, the citation of ChatGPT's notes, the macro `\Z`).
