# Drafting rules for the order-14 note (writeup/order14/)

The note proves: no explicit Runge–Kutta method with 24 stages has order 14, even for linear problems
y' = M(t)y; with the 25-stage method of FINDINGS 74 this gives S(14) = 25. The argument is ChatGPT's case split
(`cgpt/order14-24/`, read-only, never run or import its code), shortened as proposed in
`cgpt/order14-24/simplifications/README.md`. Every case and quoted input of the original split was checked twice by
our agents (FINDINGS 208–252, folders `realization/checks/o14_*`, `realization/checks/cgpt_o14_*`,
`realization/one_more/order14*`). The simplifications are being checked now (folders
`realization/checks/o14_simpl_*`); write them as proposed, and flag in your report anything you doubt.

## Files

- Main file `order14.tex`, shared notation `macros.tex` (do not edit; propose additions in your report).
- Each drafter writes only its own files in `sections/` and its notes in `drafting/<part>/`.
- Bibliography: propose entries in `drafting/<part>/refs.bib` (verified authors, title, venue, year from the PDF in
  `literature/` or a web search; never from memory). The companion note is `writeup/proof/short_proofs.tex`; cite it
  as `\cite{shortproofs}`.

## Notation

- Use the notation of `writeup/proof/short_proofs.tex`: generalized tableau (A, C, eta, b) with n = 24 stages,
  word columns and rows, E_l, F_l, \hE_k, \hF_k, column and row polynomials, J and J^*, \ang{f} = \int_0^1 f,
  \PP_k, mu_j, \widehat mu_j. Cite its lemmas by name (separation, growth, end, reflection, opening lemmas).
- The reflected pairing B(f,g) = \int_0^1 f(t) g(1-t) dt is written `\pair{f}{g}`. The derivative pairing is
  `\dpair{a}{d}`. Opening states `\Ia, \Ib, \IIa, \IIb`; end types A and B.
- ChatGPT's text reuses letters (H with three meanings; B as the pairing and as a scalar polynomial; a, b, c, d
  reused across sections; tau for several traces). In the note, **no symbol has two meanings**. b is the weight row,
  c_i the nodes, A the tableau matrix. Pick new letters for local objects and declare them at the start of the
  section ("In this section, ..."). List every symbol you introduce, with its meaning, in
  `drafting/<part>/symbols.md`, so the supervisor can merge them into a notation table.
- Write "the field K of characteristic zero" for the coefficient field; the conclusions hold over every such field,
  hence over R and C.

## Level of detail

- Full hand proofs for hand arguments (statements labeled [P] in the sources), cleaned up and complete.
- For each computational step: state the claim precisely as a lemma; say what was computed, in which ring
  (Q, Z_(p), F_p with Hensel lifting), the key numbers (degrees, counts, orders), and why the computation implies the
  claim over characteristic zero. Do not reproduce large polynomials. Point to the repository folder of the
  computation and of its two checks with `\repo{...}` and `\findings{...}` (e.g. "checked twice,
  \findings{231}, \findings{251}").
- Statements proved only modulo a prime are never used as proofs. If you find one in your part that is not lifted
  (Hensel, a certificate over Q, or a bound), stop and report it.
- Large exact certificates: one sentence on the identity checked and its size.
- Keep a computation's labels honest: "an exact computation over Q shows", "a computation modulo p = 65537 together
  with Hensel's lemma shows".

## Style

Read `~/AI access/STYLE.md` in full and follow it. In particular: American spelling; plain technical prose,
no pitch-deck language; introduce every display in a sentence; "we" for choices and actions; match the verb to the
evidence; say a thing once; each section opens with what it proves and how, in plain paragraphs.

## Checking while drafting

Check every displayed formula and every number you write against its source and, where it was checked, against the
check folder's logs. Record each check in `drafting/<part>/checks.md` (statement, where verified, how). Quick local
checks only (under a minute and 1 GB); you need no workstation jobs. If the source and a check record disagree, use
the checked value and report the difference.

## Credit

The argument is ChatGPT's (OpenAI), proposed in rounds of December 2026 and checked by Claude agents. D. K. Zhang's
dimension argument and span-closure verifier and earlier work, and the joint work with Zhang and Moenius, are credited
in the introduction (the supervisor writes it). Do not write acknowledgments in your section.

## Compile

Make sure your section compiles alone: copy `order14.tex` to `drafting/<part>/test.tex`, comment out the other
`\input` lines, and run `pdflatex` there (output in your drafting folder). Report remaining warnings.

## Report

Final message to the supervisor: files written, the structure of your section, page count, every place where you
departed from the sources or found an error or gap, numbers that differ from the sources, new symbols and macros
you propose, and open questions.
