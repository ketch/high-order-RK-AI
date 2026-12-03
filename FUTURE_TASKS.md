# Tasks to consider pursuing in the future (prioritized)

Maintained by the manager session. Notation: (p, s) = (order, stages). Items marked
*(manager's suggestion)* await the user's review; the priority given is the manager's proposal.
Work already in progress is listed at the end for reference.

## High
1. *(manager's suggestion)* **Prove a first forcing lemma for Sp(9,12): $c_{12}=1$**, by computer
   algebra, after re-deriving Butcher's (6,7) lemma $c_7=1$ as a check of the pipeline. Depends on
   the Sp(9,12) result in progress.
2. *(manager's suggestion)* **Calibrate the algebraic pipeline on Sp(7,8) and Sp(8,10)** (known
   empty). Needs a faster polynomial-system generator than the sympy one.

## Medium
3. *(manager's suggestion)* **Use the 8-dimensional (9,13) families for stage removal.** Their
   extra freedom may make removing a stage (or a stage's contribution) more promising than on the
   5-dimensional families tried so far.
4. *(manager's suggestion)* **Port Zhang's constrained incremental (KKT) search**
   (`ConstrainedRKOCOptimizer`), the one idea from his code not yet tried here.
5. *(manager's suggestion)* **Searches at (10,14)**, the analogue of (9,12) one order higher, with
   the reduced and structured parametrizations and the geodesic solver.
6. *(manager's suggestion)* **Order 11 and 12 constructions** below the current upper bound of 25
   stages (Feagin), e.g. with Stepanov-type designs. The guesses are 17 and 19 stages.
7. *(manager's suggestion)* **Read Butcher (2009), CAMQ 17(3) 433–445** when it arrives, and check
   whether it changes the case-analysis plan.

## Low
8. **Exact representation of the 13-stage order-9 method of type $[1,1,1,2,3,2,1,1]$** (user's
   priority: low). Try other parameter choices for lower algebraic degree, as Moenius did, or many
   more digits.
9. *(manager's suggestion)* **Verify the spine/linear-problem correspondence** (whether Sp is
   exactly the set of conditions for linear time-dependent ODEs), using Zingg & Chisholm (1999).
10. *(manager's suggestion)* **Understand why geodesic acceleration helps** (Transtrum & Sethna,
    arXiv:1201.5885; Transtrum, Machta & Sethna, arXiv:1010.1449), and why our own port of the step
    did not reproduce the gain.
11. *(manager's suggestion)* **Exactly certified versions of the msolve "no solution" results**
    (Nullstellensatz certificate checked over $\mathbb Q$), if they are used in a proof.
12. *(manager's suggestion)* **Numba version of the structured parametrization** (`structured2.py`,
    `quadstruct.py`), whose JAX Jacobian now dominates the cost per start.

## In progress (for reference)
- Does Sp(9,12) have solutions? (subagent; `analysis/sp912/`)
- (9,12) reduced search, moving to the geodesic solver (Khashin's approach session).
- Geodesic vs MINPACK in the reduced parametrization at (13,9) (subagent; about 2 h).
- High-precision projected search to remove a stage from known 13-stage methods (Moenius session).
- Structured-search calibration at 13 stages (Initial (12,9) search session).
