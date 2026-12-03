# Tasks to consider pursuing in the future (prioritized)

Maintained by the manager session. Notation: (p, s) = (order, stages). Items and priorities
were reviewed by the user on 2026-12-03.
Work already in progress is listed at the end for reference.

## High
0. **Done 2026-12-03** (Julia ports `search/quadstruct_ns/`, `search/structured_ns/`, validated; the
   geodesic solver wins on both). **Fast structured parametrizations** (`structured2.py`, `quadstruct.py`): compute x(z) and
   dx/dz without JAX (numba, or a Julia port with ForwardDiff so the structured searches can use
   the geodesic solver, as was done for the reduced parametrization). The JAX parametrization
   Jacobian is now the largest cost per evaluation in these searches; the structured search found
   the 8-dimensional (9,13) families. Raised from low after discussion with the user.
1. **Finish the two-kill route to Sp(9,12) = ∅** (`analysis/lower_bound/NOTES.md` Sections 7-9): (B)
   needs the last cubic-weight chart of G(r; 6,6); (A) needs its branch systems made small (reapply
   the two-kill lemmas inside each branch, right-side cases a/b/c) before any Gröbner basis, tested
   first on (A') = F(1,7,9), which would also reprove Butcher's (8,10) theorem. Earlier plan: **Prove a first forcing lemma for Sp(9,12): $c_{12}=1$**, by computer
   algebra, after re-deriving Butcher's (6,7) lemma $c_7=1$ as a check of the pipeline. Depends on
   the Sp(9,12) result: none found, about 85% likely empty (`analysis/sp912/REPORT.md`). Its proposed
   route: Sp(6,7) with $c_7\ne1$ saturated, then the D(1) dichotomy and a branch analysis.
2. **Calibrate the algebraic pipeline on Sp(7,8) and Sp(8,10)** (known
   empty). Direct msolve runs on both exceeded 32 GB even with the new generator
   (`analysis/sp912/genms.py`), so this now means smaller pieces: fix $c$ to rational values or branch
   on which D(k)/span conditions fail, starting with the $c_s=1$, D(1) branch of Sp(8,10).

## Medium
3. **Use the 8-dimensional (9,13) families for stage removal.** Their
   extra freedom may make removing a stage (or a stage's contribution) more promising than on the
   5-dimensional families tried so far.
4. **Port Zhang's constrained incremental (KKT) search**
   (`ConstrainedRKOCOptimizer`), the one idea from his code not yet tried here.
5. **Searches at (10,14)**, the analogue of (9,12) one order higher, with
   the reduced and structured parametrizations and the geodesic solver.
6. **Order 11 and 12 constructions** below the current upper bound of 25
   stages (Feagin), e.g. with Stepanov-type designs. The guesses are 17 and 19 stages.
7. **Read Butcher (2009), CAMQ 17(3) 433–445** when it arrives, and check
   whether it changes the case-analysis plan.

7a. **Perturbation test of the dimension-8 (9,13) points**: are they on 8-dimensional families
   (structured-search methods and the projected-search end points) or singular points, and are the
   two kinds on the same component?
7b. **Run the 12-stage structured designs** (`moenius13_*fix34_bfreeTrue_del5..del13`, defined in
   `search/quadstruct.py` but not run), preferably with the geodesic solver after its calibration.
7c. **Explain $c_{11}=0.62$** in the two dimension-5 structured-search methods.

## Low
8. **Exact representation of the 13-stage order-9 method of type $[1,1,1,2,3,2,1,1]$** (user's priority: low). Try other parameter choices for lower algebraic degree, as Moenius did, or many
   more digits.
9. **Check the spine/linear-problem correspondence**: the Sp(9,12) agent derived it (Sp plus
   $\sum b=1$ ⟺ order p for all linear $y'=M(t)y$); Zingg & Chisholm (1999) treat only constant $M$.
   The derivation needs an independent check before it is used.
10. **Understand why geodesic acceleration helps** (Transtrum & Sethna,
    arXiv:1201.5885; Transtrum, Machta & Sethna, arXiv:1010.1449), and why our own port of the step
    did not reproduce the gain.
11. **(Now load-bearing: raise when (B) is complete.)** **Exactly certified versions of the msolve "no solution" results**
    (Nullstellensatz certificate checked over $\mathbb Q$), if they are used in a proof.

12. **Family membership of the stored methods, and exploring the solution sets** of particular
    (p, s) (user's decision, 2026-12-03: low priority; for now every method of order >= 9 is stored
    without checking families). Prototype: `analysis/family_check.py`, a greedy walk inside the solution
    set toward a target method, with random detours when stuck. On two (15,10) structured-search
    methods it stalled 2.5 and 6.7 away from Stepanov's method in both directions, so as it stands it
    can only show that methods are connected, not that they are not; the double-precision local
    dimension was also unresolved there.

## Jobs to rerun with a higher memory cap (user, 2026-12-03: possible on the workstation later)

Each failed or was stopped at its cap. Rerun them with a resident-memory cap (`systemd-run`
`MemoryMax`), not `ulimit -v`, which likely caused some of the "segfaults". Add an entry whenever a job
fails at its memory cap.

| job | where | what happened | why useful |
|---|---|---|---|
| full Sp(7,8), raw variables | `analysis/sp912/` | killed at 51 GB after 1 h 40 min | calibration of the direct Gröbner route (known empty) |
| Sp(7,8) with $c_8=1$ | `analysis/sp912/` (`sp_7_8_c1.ms`) | died at the 32 GB cap after 54 min | same |
| full Sp(8,10) | `analysis/sp912/` | died at the 32 GB cap after 38 min | same, one order up |
| D(1) branches of Sp(7,8), Sp(8,10) | `analysis/sp912/` | stopped unfinished at 16 and 21 GB | the D(1)-branch route |
| `gw3_6_6_c3` (cubic-weight chart of G(r; 6,6), char 0) | `analysis/lower_bound/ms/` | "segfault" at 15.8 GB under `ulimit -v` | last piece of lemma (B); the checker reruns it mod p |
| `gfa_6_7` (generic (A') branch, char 0) | `analysis/lower_bound/ms/` | "segfault" at 14.5 GB under `ulimit -v` | lemma (A'); now rerun with f4sat under a 32 GB cgroup |
| (A') and (A) branch systems | `analysis/lower_bound/ms/` | crashed at 14-26 GB under `ulimit -v` | lemmas (A'), (A); reruns in progress at 32 GB |

## In progress (for reference)
- (9,12) reduced search, moving to the geodesic solver (Khashin's approach session).
- High-precision projected search to remove a stage from known 13-stage methods (Moenius session).
- Independent check of the two-kill reduction and exact recomputation with Singular (proof checker subagent; `analysis/proof_check/`).
- 12-stage structured designs (item 7b) with the geodesic solver (Initial (12,9) search session, started 2026-12-03).
- Order 11 and 12 constructions (item 6; Stepanov session, started 2026-12-03, CPUs 32-43 and 50-53). Item 5 (10,14) deferred: the user expects it to be harder than (9,12).
