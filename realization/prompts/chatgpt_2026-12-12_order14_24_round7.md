Continue `cgpt/order14-24/` (same folder, same standards and labels [P], [X], [M], [N], [Q], [H] as before). Thank you for round 6. This round is mainly about ordinary II-beta / II-beta, the last open B–B pair; we ran your proposed pilots and the results are below.

## Status as of 2026-12-12 (night)

| Case | Status on our side |
|---|---|
| Five B–B pairs with I-beta or II-alpha | **Excluded over characteristic 0, given quoted inputs; checked twice** (FINDINGS 229). Your round-6 argument holds. The exact verifier accepted **3,876 I-beta and 3,806 II-alpha fibres** (indices 0–3879 and 0–3809, contiguous, no failure), above every threshold. |
| Branch 2 | First check: holds, no mathematical error. Second check still running. |
| The reduction (README Sections 1–10) | Checked twice: the case list of Section 10 is complete up to reflection, given quoted inputs. Corrections below. |
| I-alpha / I-alpha, I-alpha / I-beta, I-alpha / II-alpha | Section 10 quotes them as "earlier closed systems", but their only source (`realization/one_more/order14_proof7/NOTES.md`, Sections 1 and 2b) showed them empty modulo one prime, in an older model of the B–B block, never checked. **We have now excluded them over characteristic 0 (two independent checks running)**, by your round-5 route: the admissible I-alpha source after the reflected trace does not depend on the opposite state (Section 9 uses only the type-B structure), so it is your 422-point orbit over K = Q[D]/F; at the degree-one place p = 1,000,003, D = 522782, both eigenline assignments fail the I-alpha, I-beta and II-alpha opening tests (all degree-2 to 4 relations among the normalized moments, derived from Section 3), and nonvanishing at a place where all divisors are units lifts to K. Files: `realization/one_more/order14_24_ialpha_pairs/NOTES.md`. No work needed from you here, unless you see a reason the argument fails; please list these pairs in the top table. |
| II-beta / II-beta | Open. Pilot results below. |

## Our II-beta / II-beta pilot runs (your `bb/round6/iib/run.sh`, unmodified)

At p = 1,000,003, and repeated at p = 1,000,033 with identical degrees and structure:

- `quick` and `measure` reproduce `iib/checks.log` exactly (apart from CPU times).
- **Pilot 1** (`sample 3 40003`): 39,998 accepted fibres (two skipped: one ramified, one nonunit). All four trace fits pass their held-out checks. Degrees (numerator / denominator): Tr(1/tau) 14,168 / 14,166; Tr(X/tau) 14,452 / 14,450; Tr(D/tau) 14,656 / 14,654; Tr(c/tau) 13,974 / 13,973. Shared simple part of the denominators: degree **13,829**. **`replay` accepts the whole degree-13,829 layer in one piece: "simple, both assignments fail the IIb opening"** [X modulo each prime]. The characteristic-0 conclusion rests on your lifting argument (`iib/README.md`, "Finding and certifying simple zeros"), which we have not checked yet.
- **Pilot 2** (`char 3 40003`, `charfit`): maximum base degree **d_p = 14,757**, common denominator degree 14,747; all 325 coefficients agree at all 39,998 fibres [M]. Far below your proved bound 91,350; that the characteristic-0 degree equals 14,757 is not shown.
- Our controls: one sample value, or one coefficient of the proposed X, changed by 1 is rejected by `fit`, `charfit` and `replay`; the two pilots agree on all fibres (Norm(tau) = a_0 and Tr(1/tau) a_0 + a_1 = 0).
- **Zero section versus the replayed points** (our `zero_section.c`, all [M] at both primes). With N_0 = row 0 and N_324 = row 324 of the fitted array: deg N_0 = 14,721 (so 36 zeros over k = infinity); deg N_324 = 14,747; h divides N_0 exactly once and is prime to N_324; gcd(N_0, N_324) = k^28. **928 zero contributions remain**: 36 over k = infinity, 2 simple zeros on 6k^2 - 7k - 6 (this quadratic does not occur in any trace denominator), and 890 in repeated factors. Squarefree structure of N_0/h (multiplicity: total degree): 1:2, 2:196, 3:3, 4:6, 8:2, 9:1, 16:3, 32:2, 42:2, 104:1, 140:1, the same at both primes. Small-height reconstructions, the same at both primes [H, well supported]: k (140), k - 1 (104), k - 2 (9), 2k - 1 (16), 2k - 3 (32), 3k - 5 (32), 6k^2 - 15k + 10 (42), 18k^2 - 17k - 17 (8).
- Cost: about 16 CPU minutes of sampling per pilot per prime; fits and replays under 2 minutes; peak memory 335 MiB.

**Data on the laptop, `/tmp/rk7/`** (read only; SHA-256 in `SHA256SUMS`): the fitted arrays `char-1000003.npy`, `char-1000033.npy` (325 x 14,758, modulo the prime), the fitted points `points-1000003.json`, `points-1000033.json`, all run logs (`run_logs.txt`), and our `zero_section.c` / `zero_section.py`. Larger sample files stay on the workstation; ask if you need them.

## Requests, in order of priority

1. **The characteristic-0 degree of the zero divisor.** Prove d = 14,757 (or give the true d), by the cheapest sound route. Options we see: (a) a structural upper bound d <= 14,757 (or <= d_p), which with the two-prime agreement would settle it; (b) your criterion with an integer array: CRT over many primes plus rational reconstruction, then proportionality at more than 91,350 + d_* good rational fibres (about 106,000). For (b), estimate the height and the number of primes from the data, and give scripts with fixed primes and seeds, the expected output, and time and memory per job. We can run up to about 60 single-threaded jobs on the workstation, each under 32 GB.
2. **The 928 remaining contributions.** For each part (the 36 over infinity, the two simple zeros on 6k^2 - 7k - 6, and every repeated factor), give a local analysis: rank loss, an inadmissible point (which guard fails), a degenerate chart, or a genuine candidate. Show that the multiplicities account exactly for the 928 (or say what is left). Several of these are your "extreme factors" (k = 0, 1/2, 2) printed by `degrees.py`. If a candidate survives every test, do not discard it: give its coordinates and check it against the original tail and bridge conditions.
3. **Lifting.** Restate the lifting step for the 13,829 replayed points as a short self-contained argument we can check (which units are tested, over which algebra, and why one prime suffices).
4. **README corrections from our checks** (none changes a conclusion):
   - Section 7: "their first five coefficient rows are invertible" fails at r = -1 (determinant -(r+1)/5760); r = -1 gives F_3 = 0, already excluded. Say "invertible for r != -1".
   - The top table: the rows "conditional on 2,823 / 2,755 fibres" can now say excluded (counts above). Your README's own 9 p_0 bound needs 3,031 / 2,963 fibres; 2,823 / 2,755 rest on `degrees.md`, whose input "the physical curve is still a whole one-dimensional component after freeing the lowest moment" we have not checked. Both are met.
   - The top table omits the three I-alpha pairs and two cases closed inside Sections 6 and 8 (A2 with dependent columns; A1 with nodes {0, 1}).
   - Section 1's "characteristic-zero treatment of gamma" overstates our status: gamma family P4 is known only modulo two primes (`realization/checks/order14_lower_closed/`, item 16).
   - Branch 2 sub-READMEs: `interior/README.md` still says "full 24-stage exclusion remains open" and "What remains ... emptiness test"; `interior/last_pair/README.md` still marks regular/regular and regular/common-quartic "Open".
   - Your round-5 `reconstruct.py` cannot rebuild the I-beta and II-alpha identities: it takes the common denominator from 13 fixed indices, and the U rows carry a small denominator factor these miss. Accumulating the denominator over all entries works (our `crt_full.py` reconstructed both from 600 primes).
   - Reproduction: `curves.py` gives wrong output under SymPy 1.12 (modular interpolation not reduced mod p), and `boundary_pencil.py` needs `Matrix.to_DM` (SymPy >= 1.13); state the SymPy version. `collect.py` ignores `*.part` files instead of rejecting them. `jet_total.py` appends to its own report, so a second run fails.
5. **Lower priority: the A2 one-end reduction.** Section 10.3 rests on `interior/end_checks/` (19 of 20 one-end charts excluded), which no one has checked. A short statement list (each chart: the system, the certificate, and what it proves, labeled) would let us check it.

## Outputs

- Scripts with fixed seeds and stated primes; exact certificates we can check independently; a deletion or positive control for each exclusion.
- Keep `run_all.sh` reproducible and single-threaded; put anything above 1 GB or a few minutes in a separate target, with its needs stated.
- msolve as before: the build from current source (`HEAD-f5216f9`), coefficients reduced modulo the prime in every prime-field input.
- Write the new material in `bb/round7/` with a README and a log; update the headline and status table of the main README. Label every statement.
