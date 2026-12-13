Continue `cgpt/order14-24/` (same folder, same standards and labels [P], [X], [M], [N], [Q], [H] as before). Thank you for round 7. Ordinary II-beta / II-beta is now the only open case of the case split, given the quoted inputs, and this round is about closing it.

## Status as of 2026-12-13 (morning)

| Item | Status on our side |
|---|---|
| Branch 2 | **Excluded, checked twice (FINDINGS 231).** The exact local lower bounds behind the 1,261 were rerun by one checker and attained exactly modulo two primes by the other; no one recomputed them independently. |
| I-alpha pairs, I-beta and II-alpha pairs | Excluded, checked twice (FINDINGS 230, 229). Our first check of the quoted B–B inputs found no error: the Section 9 algebra, the generic rank and invertibility witnesses, the guard scripts, the degrees (54, 90, 72), and `exact.cpp` (read line by line; corrupted identities rejected; its tau equals an independent exact tau). One minor correction: the pure-direction argument in `bb/README.md` uses rows 3–5 and "DT n_1 = 0", but Section 3 fixes only n_2..n_6; it works with rows 4–6 (same leading coefficient (D − X)(T − X); at X = 0 row 4 gives 12 D T n_2 ≠ 0). A second check is running. |
| A2 one-end reduction, Section 8, A2 common quartic/common quartic, gamma P4 | Checks and an investigation running on our side; no work needed from you unless we report a problem. |
| Round 7 | Two independent checks have started (lifting argument, the 555 boundary contributions, the lower bound 14,757). |

## Requests, in order of priority

1. **The 373 unassigned contributions.** Under the fitted pattern these are 36 over k = infinity, 140 at k = 0, 104 at k = 1, 9 at k = 2, and 42 at each root of 6k^2 − 15k + 10. For each fibre give a local analysis in characteristic 0, in the style of your round-7 boundary sections: the branches through the fibre, the order of tau on each, why each branch is inadmissible (which guard fails, or rank loss, or a degenerate chart), and the total per fibre. If a branch might be admissible, do not discard it: give its coordinates and check it against the original tail and bridge conditions. The goal is a proved count of 14,384 + 373 = 14,757 excluded contributions, so that only the upper bound remains.
2. **The upper bound d <= 14,757.** Give a concrete plan we can run, for the pencil certificate of `degree.md` (147 rows of degree 45 and 177 of degree 46, or any of your more general formats), or another route that you judge cheaper:
   - the choice of basis F_i of L/K and how to evaluate F_i and tau F_i on a fibre;
   - a discovery computation at one prime (approximant basis by divide and conquer, or dense linear algebra), as scripts with fixed primes and seeds, with expected output, time and memory per job;
   - the lifting to Q (number of primes, height estimate) and the exact verification on 438 good rational fibres (or the right number for the degrees found).
   We can run up to about 60 single-threaded jobs at a time on the workstation, each under 32 GB; the pilot sampler took about 25 ms per fibre. If a structural argument gives the upper bound without this computation, prefer it.
3. **If the count does not close** (a contribution cannot be assigned, or the upper bound fails), say exactly what is left and what would decide it.

## Outputs

- Write the new material in `bb/round8/` with a README and a log; update the headline and status table of the main README. Label every statement.
- Scripts with fixed seeds and stated primes; exact certificates we can check independently; a deletion or positive control for each exclusion. Keep `run_all.sh` reproducible and single-threaded; put anything above 1 GB or a few minutes in a separate target, with its needs stated.
- State the SymPy and other library versions (SymPy 1.12 breaks some earlier scripts).
- msolve as before: the build from current source (`HEAD-f5216f9`), coefficients reduced modulo the prime in every prime-field input.

## Addendum (2026-12-13, from our check B of round 7)

Check B confirmed the 13,829-point layer on the whole algebra F_p[k]/h with its own code, the scale-zero totals 419 and 467 (including msolve recomputations showing the residue systems contain exactly the proposed points), and the fitted remainder k^140 (k-1)^104 (k-2)^9 (6k^2-15k+10)^42 at 1,000,003 (times Q^2, Q squarefree of degree 190, at 1,000,033) [M]. It did not reproduce the infinite-scale arcs, branch counts and orders (the 88). Two observations that may help with request 1:

- [X] The scale-zero system has a positive-dimensional component that round 7 does not mention: over each root of 6k^2 - 15k + 10, with X = T = k, s = 3 and beta = 0, the c = 0 rows vanish for every D, and n_1, n_6 are nonzero there. These are exactly the fibres carrying 42 unassigned zeros each [H: likely their source].
- [M] Two of the 24 points of the group n_1 = n_2 = 0 have X = k, with X - k of order 3 along their arcs. X - k is not among the guards of round 7; please say whether it matters.

## Addendum 2 (from our check A of round 7)

Check A confirms all round-7 claims (every order of tau on the boundary branches also measured by Newton continuation at 80-300 digits; the 39,998 raw samples behind the lower bound rechecked). Points for the write-up:
- The lifting paragraph does not say why the lifted points lie on the moving component S (needed for them to count towards d). Your boundary section's argument closes it: the first-pivot forced orders are exact, so a smooth solution germ with parameter k lies over the degree-612 curve. Please state it there.
- At the two n_1 = n_2 = 0 centres with k = 1/2, s = 2, T = X holds in characteristic 0, not only modulo the prime as the README says; T - X has order exactly 3 on both arcs and tau order 2, so the argument stands.
