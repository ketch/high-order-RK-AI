# Check B of ChatGPT's round 7: ordinary II-beta / II-beta (order 14, 24 stages)

Checker B (independent recomputation), 2026-12-13. Claim (`cgpt/order14-24/bb/round7/README.md`): at least 14,384
units of the zero divisor of the reflected trace tau in characteristic 0 are accounted for by excluded branches:
13,829 simple lifted points of the first pilot, 467 at scale zero and 88 at infinite scale; the fitted
characteristic degree is 14,757 at two primes, so 373 remain (upper bound open).

Approach: own code only (Julia/Nemo, SymPy, msolve); no code of ChatGPT was run or imported. Reused: our checked
round-5/6 code for the pairing, local identity, reflected plane, tau and the II-beta opening tests. Inputs: the
proposed points (`points-P.json`), `boundary.json`, the fitted arrays (`char-P.npy`). Labels: [P] proved (our
argument), [X] exact computation (here: exact over F_p in a residue algebra, or over Q), [M] modulo a prime, [Q]
quoted. Details and reproduction: `NOTES.md`.

## Verdicts

| Task | Verdict |
|---|---|
| 1. The 13,829-point layer | **Confirmed [X over F_p, P for the lift]**, on the whole algebra F_p[k]/h (deg 13,829) at p = 1,000,003, and also for the second file at 1,000,033. h squarefree; with (T, s, beta) from rows 4-6 the local identity holds identically; tau = 0; all guards are units (k, k-1, X, delta, D, T, c, D-T, D-X, T-X, n_6, the opening vector, affine pivot, f_1, u_1, kernel pivot minor, det H, tr S); the 7x7 Jacobian of (E_1..E_6, tau) in (k, X, D, T, s, beta, c), computed by dual numbers (instead of the modulo-h^2 step), has unit determinant; for both eigenline assignments r has a unit X^3 coefficient and the norm of q mod r is a unit, so the II-beta opening is excluded on every factor. Negative controls (X, D or c perturbed) fail the source equations; planted II-beta openings pass the r, q test's zero-norm check; at the F_p-rational root our full II-beta test also excludes both assignments. Deletion control as stated (w-assignment passes joint moments and scalar rows). |
| 2. Boundary contributions | **Scale zero confirmed: 419 and 467** [M for the modular groups with a characteristic-0 argument of our own, X for the cubics]. Our derivation of the regular rows equals the README's recurrence exactly; all 110 + 80 + 12 + 24 residue points and both cubics solve the c = 0 rows with unit 6x6 Jacobian; the arcs vary at orders c^1, c^2, c^1, c^3; tau has order exactly 2 on each modular branch (unscaled Laurent computation and an independent scaled computation with unit pivots, tau = c^2 tauhat with tauhat(0) a unit; regularity of the rescaled bases from the vanishing first and second c-derivatives of the rows); the cubics give orders 2 and 3 exactly over Q. **The residue systems are recomputed with msolve**: with our saturations, case n_1 != 0 has exactly 128 = 110 + 12 + 3 + 3 solutions, case n_1 = 0 exactly 80 (same k-polynomial as the group), case n_1 = n_2 = 0 exactly 24, all equal to the proposed groups. **Infinite scale (88): only the centres are confirmed [X]**; the ramified arcs, branch counts and orders of tau were not reproduced. |
| 3. Fitted structure | **Confirmed [M] at both primes.** Max base degree 14,757, deg row 0 = 14,721 (36 at infinity), row gcd 1, gcd(row 0, row 324) = k^28; row 0 / (h * boundary supports with the stated multiplicities, each exact) leaves k^140 (k-1)^104 (k-2)^9 (6k^2-15k+10)^42 times, at 1,000,003, nothing else (after the squared degree-110 and degree-80 supports), and at 1,000,033 a square of a squarefree degree-190 factor. |

No error found in the parts checked.

## Additional findings

- [X] The scale-zero system has a **positive-dimensional component** that round 7 does not mention: over each root
  of 6k^2 - 15k + 10 (= phi, the opening coefficient a = k^3 phi vanishes), with X = T = k, s = 3, beta = 0, the
  regular rows at c = 0 vanish for every D, with n_1, n_6 nonzero. msolve needed the extra saturation by (X - k)
  to become zero-dimensional. These k-values carry 42 unexplained zeros each in the fitted pattern, so this line is
  a likely place to look for them [H]. It does not affect the 467, which counts simple points only.
- [M] Two of the 24 points of the n_1 = n_2 = 0 group have X = k (X - k has order 3 along their arcs), and two others
  have T = X (order 3, as the README states). X - k is not among the guards ChatGPT lists; we did not decide whether
  it matters.

## Not checked

- Infinite scale: arcs, ramification, branch counts and orders of tau (the 32, 48 and 8). Only the limiting points
  and the arithmetic, plus consistency with the fitted multiplicities [M].
- That each scale-zero branch belongs to the moving component (README, "At each lift ...") [Q]; we checked the guards
  at c = 0 only.
- The upper bound 14,757 and `degree.md` (not part of this check). The completeness of the boundary lists is not
  claimed by round 7 and was not needed; our msolve counts are completeness statements only under our saturations.

Recommendation: commit this folder (`CHECK.md`, `NOTES.md`, `code/`, `logs/`).
