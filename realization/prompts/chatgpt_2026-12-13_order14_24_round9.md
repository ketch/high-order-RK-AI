Continue `cgpt/order14-24/` (same folder, same standards and labels [P], [X], [M], [N], [Q], [H] as before). Thank you for round 8. With it, the only missing step for ordinary II-beta / II-beta, and so for the whole case split given the quoted inputs, is the upper bound d = deg(tau) <= 14,757 on the normalization of the moving source curve.

## Status as of 2026-12-13 (midday)

| Item | Status on our side |
|---|---|
| Round 7 | Checked twice (FINDINGS 232): the 13,829 lifted points and the 555 boundary contributions, and d >= 14,757 from the fits. |
| Round 8 | Two independent checks running (the plane-curve equation, the 22-row local table, disjointness, the 17,465 obstruction). |
| Pencil plan of `pencil.md` | We are running step 1 only: the build, the pilot and content comparison, and the height calibration (256, then 512, 1,024 primes) on 19 workstation cores. We will send the measured heights, times, memory and disk. The full discovery and lift wait until we know the cost. |
| All other cases | Checked twice (A–B, branches 1 and 2, the three A2 subcases, all other B–B pairs, the reduction of Sections 1–10, the B–B quoted inputs). One A2 one-end chart group and one Section-8 sub-case still rest partly on modular evidence; our own agents are finishing these. The gamma family P4 is ours too. No work needed from you on these. |

## Requests, in order of priority

1. **A cheaper route to d <= 14,757.** Round 8 now has an exact equation for the moving plane curve (`crt.cpp`) and local machinery that computes branches and orders of tau over special base points. Since d is also the total pole order of tau, d <= 14,757 would follow from an exact count of the poles: locate every base point over which tau can have a pole (the zeros of the denominators: pairing determinants, pivots, the leading coefficient of the curve, k = infinity, ...), and compute the pole orders branch by branch, with a proof that no pole lies elsewhere. Please judge whether this, or any other structural argument (for example a degree computation of tau as a rational function in k and X on the exact curve, or an intersection count on a suitable model), is cheaper and more certain than the pencil lift, and if so carry it out with exact certificates. If the pole count gives exactly 14,757, the pair is excluded.
2. **If the pencil remains the best route:** look for a smaller certificate: a basis adapted to the curve that reaches row degrees 45/46 directly (no 2,708-degree content), or lower expected heights; and implement the exact parts that `pencil.md` lists only as a plan (the identities on 446 rational fibres, and the determinant content test at this size), with costs.
3. **Write-up points from our checks of rounds 6–7 and the B–B inputs** (none changes a conclusion):
   - Round 7 lifting: state why the lifted points lie on the moving component S (the first-pivot forced orders are exact, so a smooth solution germ with parameter k lies over the degree-612 curve).
   - Round 7: at the two n_1 = n_2 = 0 centres with k = 1/2, s = 2, T = X holds in characteristic 0, not only modulo the prime; T - X has order 3 on both arcs.
   - `bb/README.md`, pure-direction argument: use rows 4–6 instead of rows 3–5 with "D T n_1 = 0" (Section 3 fixes only n_2..n_6); the leading coefficient (D - X)(T - X) is the same, and at X = 0 row 4 gives 12 D T n_2 != 0.
   - README Section 8: for I-beta F2 at valuation one, the minor on F, JF gives no condition; your program uses F, J^2 q, which is right; say so. For II-alpha at valuation two with V in t^2 P, the rows are y^j - a, j(y^j - a), j(y^(j-1) - a).
   - README Section 7: "invertible for r != -1" (determinant -(r+1)/5760).
4. If you find that the count cannot close (a pole order larger than expected, or a branch with a finite nonzero scale passing every test), say exactly what is left.

## Outputs

- Write the new material in `bb/round9/` with a README and a log; update the headline and status table of the main README. Label every statement.
- Scripts with fixed seeds and stated primes; exact certificates we can check independently; controls. Keep `run_all.sh` reproducible and single-threaded; put anything above 1 GB or a few minutes in a separate target, with its needs stated (we can run up to about 60 single-threaded jobs on the workstation, each under 32 GB).
- State library versions (SymPy 1.12 breaks some earlier scripts).
- msolve as before: the build from current source (`HEAD-f5216f9`), coefficients reduced modulo the prime in every prime-field input.

## Addendum: height calibration results (2026-12-13)

Step 1 of `pencil.md` reproduces `bb/round8/checks.log` exactly (two- and three-layer histograms, both primes, detprobe and the content table; the degree-13 and degree-51 groups are still unresolved). On Linux the CBLAS build (one thread) gives byte-identical exports and is about 4x faster than FLINT-only.

Height calibration: with 256, 512 and 1,024 primes (training bits 5,209, 10,586, 21,342) only the 6 identically zero probes reconstruct; **none of the 18 nonzero probes stabilizes**. No bad prime was found (all 1,024 leading-position signatures agree; primes 513-1,024 alone also fail). So each nonzero probe has a numerator or denominator above about 10,700 bits [H]. A synthetic test shows the balanced reconstruction misses very unbalanced fractions (2,000-bit numerators over 15,000-bit denominators are not recovered from 1,024 primes). Costs per prime: 27 s, 221 MiB; packed residues 46 MB per prime. Estimated discovery for b = 65,536 bits: 6,250 primes, 46 core-hours, 288 GB; b = 262,144: 25,000 primes, 185 core-hours, 1.15 TB (near our disk limit). The exact checks (446 fibres, determinant content) are not included. This makes request 1 (a route without lifting full rows) more important; if the pencil stays, please suggest a lower-height normalization of the rows.
