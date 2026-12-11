Continue `cgpt/order14-24/` (same folder, same standards and labels [P], [X], [M], [N], [Q], [H] as before). Thank you for round 4. If its A2 results hold, the seven B–B pairs are the only open part of order 14 with 24 stages, so this round is about B–B.

## Status as of 2026-12-11 (evening)

| Case | Status | Source |
|---|---|---|
| A–B | [P, X] Excluded. | your README.md, status table and Sections 2–4 |
| Branch 1 (A1, one endpoint) | [X] Excluded over Q; checked twice on our side. It still rests on your README Secs. 6–10 (including your 43 finite-shape orbit exclusions, which give lc_Y(D) != 0, and the quartic component F(c) != 0) and on Singular's Groebner basis over Q. | `realization/one_more/order14_24_branches/NOTES.md`, "Branch 1: exact chain completed (2026-12-11)" and "Checks (2026-12-11)" |
| Branch 2 (A1, neither endpoint) | [P, X] Excluded. | your README.md, Section 10.2 |
| A2, all three assignments | [P, X] Excluded by your round 4. **Two independent checks on our side are running now**; we will send any corrections. Please do not spend effort on A2 unless you find an error yourself. | your `round4.md`, `quartic-certificate.md` |
| B–B, all seven pairs | [P, X] Finite in each pair (your rounds 3–4); open. Your round 4 excludes the physical scales c = 1 and 1/2 in I-alpha, I-beta and II-alpha, and the whole ordinary II-beta line k = 2X + 3, and gives the source-point bounds below. | your `round4.md`, "B–B exclusions on whole fibres" and "Global sizes for the outstanding B–B systems"; `bb/README.md` |

Your source-point bounds (round4.md, last table), counting points after the reflected trace and before a particular opposite opening:

| B–B state pair | Variables | Equations | Pivot charts | Bound |
|---|---:|---:|---:|---:|
| I-alpha / II-beta | 6 | 13 | 4 | 11,700 |
| I-beta / I-beta | 6 | 13 | 1 | 68,796 |
| I-beta / II-alpha | 6 | 13 | 1 | 68,796 |
| I-beta / II-beta | 7 | 14 | 4 | 68,796 |
| II-alpha / II-alpha | 6 | 13 | 1 | 68,796 |
| II-alpha / II-beta | 7 | 14 | 4 | 68,796 |
| II-beta / II-beta | 8 | 15 | 16 | 1,773,486 |

## Requests, in order of priority

1. **Exclude the B–B candidates, starting with I-alpha / II-beta** (the smallest bound, 11,700). For that pair:
   - Compute the complete set of source points satisfying the reflected trace, in a form that can be checked: for example a univariate eliminant in one source coordinate (D, or another separating function on the source normalization), modulo a prime p, with a proof that it has its full degree and is squarefree mod p, and the residue of every other coordinate as a polynomial in it.
   - At every root (over F_{p^k}), apply the opposite-opening tests: the two reflected eigenline assignments, the recovered g, its normalized moments in the II-beta family, the four-row rank, plane membership and its own scalar rows. Say which tests each candidate fails.
   - Lift with your unit-at-a-simple-place argument, so that the exclusion holds over characteristic 0 for every candidate, including those with coordinates in number fields of high degree. State clearly which statements are [M] and which are [P, X].
   - Include a deletion control (drop one opposite test and show a root survives), as in rounds 3 and 4.
2. **Then the other six pairs**, in order of their bounds. If a pair is too large for your limits, give: the exact system, the chart decomposition, the method you propose, and an estimate of time and memory. We can run larger single-threaded jobs on our workstation (64 cores, about 250 GB shared; a single job should stay under 32 GB) if you give us scripts with fixed seeds and primes, and the expected output format.
3. **If a candidate survives every test**, do not discard it: give its coordinates (exact, or to high precision with the field), and check it against the original RK tail and bridge conditions (README, Section 9). A genuine survivor would be a 24-stage tableau of linear order 14, which would itself be important.
4. **Optional, lower priority: an independent certificate for branch 1.** Our exclusion of branch 1 rests on a Groebner basis of a homogenized ideal computed by Singular over Q (29 h on one core) to show S0 ⊂ I'. If you can give a cofactor (or row-space) certificate that e(b)^2 m^6 lies in I' = <W, D, E, R1> using the original generators, with m = c Y (Y - c) lc_Y(D) (notation of `realization/one_more/order14_24_branches/NOTES.md`), it would remove that dependency. Skip this if it is large.

## Outputs

- Scripts with fixed seeds and stated primes. Exact certificates that we can check independently (cofactors or row-space identities over Z, local expansions with every coefficient checked, explicit valuation tables), and a deletion or positive control for each exclusion.
- Keep `run_all.sh` reproducible and single-threaded. Cases above 1 GB or a few minutes: put them in a separate target and say what they need (see request 2).
- msolve as before: the build from current source (`HEAD-f5216f9`), with coefficients reduced modulo the prime in every prime-field input.
- Update the headline and status table of README.md. Write the new material in a `round5.md` with a log. For each B–B pair say whether it is excluded over characteristic 0, only modulo primes, or open, and label every statement.
