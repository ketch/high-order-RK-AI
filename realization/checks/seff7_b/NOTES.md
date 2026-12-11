# Checker B of `effective_order/seff7/NOTES.md`: own code, how to reproduce (2026-12-11)

Labels: [P] proved, [X] exact computation, [N] numerical, [H] heuristic, [Q] quoted. A failed search is not a proof.
Verdict and discussion: `CHECK.md`. Workstation folder `rk_chk_seff7_b` (cores 63 and 7).

Notation: alpha(t) = b^T Phi(t) (character of the method), e(t) = 1/gamma(t) (exact flow), beta = conjugating
character with beta(.) = 0, product (chi*psi)(t) = sum over admissible cuts of t of chi(pruned forest) psi(trunk)
("chi first, then psi"), effective order p: (alpha*beta)(t) = (beta*e)(t) for |t| <= p. "(s, p)" in this folder =
s stages, effective order p (note: `seff7/NOTES.md` writes (p, s) in some tables and (7, 7) for both).
c_2 = a_21. "res" = max over the trees t of the system of gamma(t) |(alpha*beta)(t) - (beta*e)(t)| at the end
point of a start (Float64); "ok" = res < 1e-10; "gap" = min_{i != j} |c_i - c_j|.

## Code (none of the author's code is used; I read `eosearch2.jl`, the `alpha_of` override in `cvp_lib.jl` and the `dot` lines of `eosearch.jl` for item (c), and the family definitions in `famcount.py`)

- `eob.py`: trees (canonical nested tuples), gamma, admissible cuts of the concrete tree (edge sets, so
  multiplicities come out of the enumeration), the product, and two formulations:
  `System` (joint unknowns A, b, beta on family trees of orders 2..p-1; families must be cut-closed, asserted) and
  `Elim` (beta eliminated exactly, order by order, from the equations at the trees u o .; residuals at the other
  trees; 49 residuals at p = 7, per order 1, 1, 1, 2, 5, 11, 28).
- `test_eob.py` [X/N]: tree counts 1, 1, 2, 4, 9, 20, 48, 115; e*e = e^2 exactly on all trees of order <= 7;
  the character of "method 1 then method 2" (concatenated tableau) equals alpha1*alpha2 (error 1e-12, random
  tableaux); analytic Jacobian vs central differences (relative 9e-11); at the stored methods
  `s8_p7_eff_p7s8A_{1,9}` (p = 7) and `s6_p6_eff_p6test_{1,5}` (p = 6) with their stored beta, the residual in
  150-digit arithmetic is 2e-142, 4e-129, 5e-96, 1e-143; solving for beta alone (A, b fixed) reproduces the
  stored beta to 3e-16; the (6, 6) method `p6test_1` has residual 2.4 at p = 7 (negative control).
- `famcount_b.py` [X]: conditions per order on a family = (family trees of order n) - rank L_n restricted, with
  L_n built from my cut tables; exact rank (sympy).
- `export_tables.py` -> JSON term tables; `eobj.jl`: the joint residual in Julia (bilinear b^T Phi, no
  conjugation), Jacobian by ForwardDiff, NonlinearSolve `LevenbergMarquardt()` (3000 iterations, abstol =
  reltol = 1e-15; the project's default solver); starts: A, b normal with standard deviation `initscale`, beta 0.
  Option `EOBJ_PC=1` (with c_2 fixed): unknowns c_i in place of a_i1, c_2 a_i2 in place of a_i2,
  B = b_1 + b_2 and c_2 b_2 in place of b_1, b_2 (same equations, rescaled unknowns; the "partial chart" idea of
  `seff7/NOTES.md` Section 3, built here independently).
  `tj.jl` + `make_z.py`: the Julia residual at the stored (8, 7) method `A_1` (all trees, L3, H3) is 1.2e-14 and at
  `s6_p6_eff_p6test_3` 2.5e-15 [N].
- `refine_b.jl`: BigFloat (256 bits) damped Gauss-Newton (mu = ||r||^2) from a candidate; genuine solutions
  converge quadratically, spurious ones cycle near 1e-11.
- `ceobj.jl`, `ceref.jl`, `qc.sh`: complex search (LM on real and imaginary parts, bilinear b^T Phi) and its
  BigFloat refinement. `check_method.py`: 150-digit check of a stored method file (Python, independent of the Julia code).
- `search.py`: the same search in Python with scipy MINPACK LM (slow; used only for a first calibration).
- `summarize.py`: per-log counts.
- Queues: `qj.sh`, `qj2.sh` (lines "tables c2 nstarts seed name initscale maxiters [pc]").

## Reproduce

On the workstation: `python3 export_tables.py s p fam tabs/s{s}p{p}_{fam}.json` (fam = all, L3, H3, CAT),
then `julia --project=<NonlinearSolve env> eobj.jl tabs/....json c2 nstarts seed runs/name initscale 3000`
(`EOBJ_PC=1` for the partial chart), and `python3 summarize.py runs/*.log`. Logs are in `runs/` (copied here).

## Results (details and tables in `CHECK.md`)

- [N] (7, 7) with c_2 fixed at -0.5, 0.1, 0.25, 0.5, 1: no candidate in 2,150 starts; best residuals 5.5e-5 to 2.2e-4.
  Controls with the same code: genuine (8, 7) methods at c_2 = 0.25, 0.5, 0.3213 (refined to < 1e-70), caterpillar
  (7, 7) solutions and (6, 6) methods at every c_2 tried. c_2 = 0.01: 2.6e-6; c_2 = 0.001: 1.0e-7.
- [N] (7, 7) free: 0 of 300; near-misses at |c_2| ~ 1e-5..1e-4 with max|A,b| ~ 4e2..5e3. Free (8, 7) searches drift
  to small c_2 as well (spurious candidates).
- [N] leaves <= 3 at s = 7: 0 genuine of 300 starts (4 spurious candidates); height <= 3 at s = 7: 20 candidates,
  2 of 6 refined genuine; leaves <= 3 at s = 8: 93 of 100.
- [N] complex: leaves <= 3 at s = 7 has (at least) 2 genuine non-real solutions with distinct nodes; full (7, 7):
  0 of 150; full (8, 7) control: 1 genuine of 80.
- [X] family condition counts agree with `seff7/NOTES.md`; [P] the conjugation bug (`dot`) in `eosearch2.jl` is
  real, and also present in `eosearch.jl` (`resid!`) and `seff7/eosearch2r.jl`.
- Methods: `methods/` (4 new (8, 7) methods with c_2 fixed, 4 (6, 6) methods with c_2 = 1/4), `methods/subsystems/`.

## Open

No proof. Not done here: a full Newton chart; more c_2 values; complex searches with c_2 fixed; refinement of the
undecided (8, 7) candidates (linear convergence at c_2 = 0.59096, possibly singular points).
