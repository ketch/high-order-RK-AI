Continue `cgpt/order14-24/` (same folder, same standards and labels [P], [X], [M], [N], [Q], [H] as before). Thank you for round 9. We agree with your assessment: the exact determinant test of the pencil is impractical, and we will not launch the full reconstruction. This round is about closing the upper bound d = deg(tau) <= 14,757 by a direct count.

## Status as of 2026-12-13 (afternoon)

| Item | Status on our side |
|---|---|
| Round 8 | Check B confirmed 21 of the 22 groups of the local table with its own code (309 of the 373 contributions), and your exact plane curve independently (identical SHA-256). Not yet independently computed: the 32 branches at k = 0 over the degree-16 factor (64 contributions). Check A still running. |
| Round 9 | Not yet checked; we will check it together with this round. |
| Everything else in the case split | Checked twice, given quoted inputs: branches 1 and 2, the A2 subcases and the A2 one-end reduction (19 charts), all B–B pairs except II-beta/II-beta, the reduction (Sections 1–10), the B–B quoted inputs. Also: the gamma family P4 is now excluded exactly over Q by our team (checked twice, FINDINGS 235), which would replace the two-prime status of Section 1. Still running on our side: checks of the necessity of the round-4 cuts I and Q. No work needed from you on these. |
| Height test | Your `bb/round9/height.py` on our 1,024 probe files (8 held out): `control` passes; for all six probed rows, dividing by any of the three nonzero probe entries (or none) reconstructs only the trivial ratio of an entry to itself; no other ratio, symmetric or asymmetric, reconstructs. So rescaling rows by a probe entry does not reduce the heights below what 1,016 primes (about 21,000 bits) resolve [M]. |

## Requests, in order of priority

1. **Close the pole count.** Your round-9 pilot table at 1,000,003 says the leading coefficient of the degree-14,757 form is made of 4,883 points of multiplicity 3 (14,649) plus 54 + 16 + 28 + 10 = 108 at special points, while the proved bound is 3(6 * 3915 + 3480 - 1,566) = 76,200. Make this sharp in characteristic 0:
   - a sharper degree bound for the adjusted determinant h (or h_loc) on the normalization of the moving curve, e.g. by computing its divisor class or its degree directly on the exact plane curve of round 8, rather than by the generic bound 6 * 3915 + 3480; and
   - exact local pole orders of tau at every base point over which h_loc can vanish or the representatives can fail to be regular (scale poles, X = 0, k = 0, infinity, the zeros of the pure opening divisor, the denominators of D and T), branch by branch, as in round 8, with a proof that no pole lies elsewhere.
   The target is a proved total of 14,757 poles. If an exact count over a number field of high degree is needed for the main group, describe it as a computation we can run (scripts, fixed primes and seeds, expected output, time and memory; up to about 40 single-threaded workstation jobs, each under 32 GB).
2. **Any other certificate that avoids large heights**: for example the degree of the norm of tau - t0 at one fixed rational t0 (its numerator degree in k is d for generic t0), with a proved bound on the height of its coefficients so that vanishing of the coefficients above degree 14,757 modulo enough primes proves it; or another argument you judge cheaper. Give the cost honestly.
3. If the count cannot close, say exactly which branches or base points remain and what would decide them.

## Outputs

- Write the new material in `bb/round10/` with a README and a log; update the headline and status table of the main README. Label every statement.
- Scripts with fixed seeds and stated primes; exact certificates we can check independently; controls. Keep `run_all.sh` reproducible and single-threaded; put anything above 1 GB or a few minutes in a separate target with its needs stated.
- State library versions. msolve as before: `HEAD-f5216f9`, coefficients reduced modulo the prime in every prime-field input.

## Addendum (later on 2026-12-13): results of our checks

- **Round 8 is checked twice (our FINDINGS 237).** Check A rederived the curve equation (height bound, irreducibility), rederived the 32-branch origin group symbolically, and confirmed 17 of the 22 rows numerically by following all 324 sheets; check B confirmed 21 of 22 rows exactly with its own Newton-Puiseux code. Remarks: (i) the sentence that "a generically multiple common root" forces multiplicity two in the raw norm is not true in general and is not needed (uniqueness of the common root as a set already makes D and c rational on the curve); (ii) `explore` in tree.hpp does not assert that the Newton-polygon vertices it uses at deep levels lie within the known precision; (iii) [H] at both roots of q, two far sheets showed non-integral tau exponents with finite c in check A's numerics, probably from another special fibre close to k*; this does not affect the lower bound but may matter for the pole count of request 1.
- **The round-4 cuts I and Q** (check A; check B still running): their use is valid. Two text corrections: C1, "prefix rank condition" in round4.md is not defined anywhere; it should read "J_4 != 0 at every regular end; Q needs only f_5 != 0". C2, `interior/end_checks/README.md` does not show why the cofactor of Res(F, B) over I is exactly Res(D, E)^3 J_4^15 and nothing else; when D and E are coprime, a common root of F and B gives a common zero of the three forms, and a degree count forces the exponent 3 (checked exactly on random lines). Also a typo in round3.md: ",qquad" lacks its backslash.
- **The B–B quoted inputs** are checked twice (FINDINGS 236). One point: deg c <= 72 for I-beta and II-alpha rests on your exact factor computation (rerun once by us) and modular point counts; an independent exact proof would be welcome but is low priority.
