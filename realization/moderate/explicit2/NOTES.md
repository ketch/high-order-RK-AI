# Explicit Runge-Kutta methods of order 15, 17, 18, 19, 20 with 30, 37, 41, 45, 49 stages

Date: 2026-12-08. Status: numerical (80 digits), tested from the files by programs that do not use the construction. The supervisor tested every stored method with a separate power-series program (relative defects at most 2e-68 through order p; order p+1 fails). The arguments marked [P] were not checked by anyone else.

**Current status (2026-12-12):** the stage counts here are those of 2026-12-08; current best methods: `../../../README.md`.

Labels: [P] proved here; [X] computed exactly; [N] numerical; [Q] quoted; [H] heuristic count; [C] conjecture or open. Order means classical order (nonlinear problems).
Continues `../explicit/NOTES.md` (below OLD). Notation from there and from `../../nonlinear/build/NOTES.md` (below BUILD).

## 1. Results [N]

| order | stages | Zhang [Q] | file in `methods/` | trees tested | largest defect | max abs a, max abs b |
|---|---|---|---|---|---|---|
| 15 | **30** | 31 | `erk15_30_b.txt` (removed 2026-12-12; see realization/cleanup/METHODS.md) | all 141,083 through order 15 | 1.9e-67 | 5.9e4, 95 |
| 16 | none | 34 | | | | (Section 6) |
| 17 | **37** | 38 | `erk17_37_a.txt` (removed 2026-12-12; see realization/cleanup/METHODS.md) | all 1,011,311 through order 17 | 2.8e-69 | 2.2e8, 870 |
| 18 | **41** | 42 | `erk18_41_a.txt` (removed 2026-12-12; see realization/cleanup/METHODS.md) | all 2,732,470 through order 18 | 9.5e-72 | 4.8e6, 3.7 |
| 19 | **45** | 46 | `erk19_45_a.txt` (removed 2026-12-12; see realization/cleanup/METHODS.md) | all 7,421,146 through order 19 | 8.6e-69 | 2.3e6, 38 |
| 20 | **49** | 51 | `erk20_49_a.txt` (removed 2026-12-12; see realization/cleanup/METHODS.md) | all 20,247,374 through order 20 | 3.6e-61 | 4.1e11, 2.1 |
| 20 | 50 | 51 | `erk20_50_a.txt` (removed 2026-12-12; see realization/cleanup/METHODS.md) | all 20,247,374 through order 20 | 5.0e-62 | 2.6e9, 23 |

`erk15_30_a.txt` (removed 2026-12-12; see realization/cleanup/METHODS.md) is a first version at order 15 with coefficients up to 8.5e13; same tests.
Defect: abs(gamma(t) b.Phi(t) - 1), with 300-bit arithmetic (`verify_trees.py`). Series test: `series_test.py`, a copy of `../../checks/moderate_dirk/series_test.py`; three random systems in dimension 3 with exponential and rational terms. Relative defects are at most 2e-68 through h^p, and between 1e-10 and 9e-3 at h^(p+1). So the order is exactly p. Control: at order 16 the tree test reports a defect of 520 for the method of order 15.
The files are decimal approximations. **That exact methods exist nearby was not proved.** For more than 30 stages the user does not want this now; the method of order 15 has exactly 30 stages.
No attempt was made to find methods that are useful in practice: several have large coefficients and nodes outside [0,1].

## 2. Construction

Reduced equations, the choice w = 4 and the starting values for orders 15, 17, 18, 19 and for 50 stages at order 20 are from OLD.

| order | K, e | first part | second part before the chain | chain | joining |
|---|---|---|---|---|---|
| 15 | 7, 5 | 18 (Cooper-Verner 11 + endpoint + 6) | 8 | 4 | linear system |
| 17 | 7, 7 | 18 (Cooper-Verner) | 14 | 5 | Theorem E |
| 18 | 8, 7 | 22 (Stepanov 15 + endpoint + 6) | 14 | 5 | Theorem E |
| 19 | 8, 8 | 22 (Stepanov) | 18 | 5 | Theorem E |
| 20 | 9, 8 | 26 (Zhang) | 18 | 6 | Theorem E |
| 20 | 9, 8 | 26 (variant of Zhang's, Section 5) | 18 | 5 | linear system |

Theorem E is in BUILD; the idea goes back to M. Moenius, doi:10.5281/zenodo.24887326. Stepanov's method: doi:10.5281/zenodo.15429897. Zhang: `dzhang314/RKResearch`, note on 51 stages at order 20; his 26 stages were rebuilt from that text with Lemma A of BUILD (`build20.py`).

**Condition (H3).** rho must be nonzero at every stage of the second part whose node is not a mark. Stages of the seed with weight zero would violate this, so seeds for linear problems with all weights nonzero are used. [N] 7 stages, order 6: found from random starts (`seedlin.py`; rank 23, 28 unknowns). 11 stages, order 8: found by perturbing Cooper and Verner's method (`seed8.py`; rank 55 of 66 unknowns; 52 at their method). Random starts for 11 stages gave nothing in four minutes.

## 3. Tests of the parts alone [N] (`logs/build*.log`)

First parts: all trees through order K+1, for the dense output and for the marks; defects below 1e-115. Second parts: (H1), (H2) for all words; defects below 1e-116. Control: one letter more gives defects between 5e-6 and 2e-9.

## 4. One mark of order K instead of K+1 (orders 15 and 20)

OLD, Section 6, item 1: if e <= K-1, one mark may have order K only, provided the evaluation at t = 1 is one of the functionals <pi r .> on P_{e+1}. Here pi has the marks of order K+1 as zeros and r is in P_I, I = length of the chain. This shortens the chain by one.
[N] It holds in both cases tried. `joinlin.py` solves the order conditions, which are linear in the scalings z, the coefficients of null rows and the weights of the first part: order 15, 522 equations, 66 unknowns, inconsistency 1e-132; order 20, 542 equations, 141 unknowns, 2e-121. The solution is unique. With stage errors O(h^(K+2)) in the second part, as in Theorem E, there is no solution at order 15 (inconsistency 2e-5); O(h^(K+1)) is needed. [Added by the supervisor: proved and checked as Theorem F in `../cert15/NOTES.md`. At order 15 the existence of an exact 30-stage method is proved there, with a better tableau, `../cert15/erk15_30_cert.txt` (removed 2026-12-12; see realization/cleanup/METHODS.md). For the 49 stages at order 20 the theorem has the right form, but no zero of the equations has been certified.]

## 5. Order 20 with 49 stages

1. *Marks.* pi_5 has the zeros 0 and m1..m4 (order 10). pi_5 r has degree 10, represents f(1) on P_9 and vanishes at 0. These conditions determine the product, and m1..m4 are interior nodes of the 11-point Lobatto rule on [0,1] [P].
2. *Second part.* The 13 equations contain the marks and the last chain nodes only through the product pi p_4. So they are the equations for 50 stages with 1 - d x6 = w, the extra mark of order 9.
3. *Hidden relation* [N]. At the six solutions with 50 stages that were used, the four marks and 1 - d x6 cannot be varied independently: the Jacobian of 13 + 5 conditions has rank 17. So w cannot be prescribed together with the Lobatto nodes. With Zhang's prefix w is one of finitely many numbers, and 55,000 starts gave only solutions with s1 or s2 in {0, 1}, which are not admissible (`search49.py`).
4. *A larger family of prefixes* [N rank, then algebra]. Zhang's stages 17 to 19 are the case p = (1/2, (1-1/sqrt 3)/2, (1+1/sqrt 3)/2) of a family with free nodes p1, p2, p3 (`prefix.py`). The functional C of order 9 is zero on Jq, J(tq), J(t^2 q), J^2 q, J^2(tq), J^3 q, which have rank 5, and on (t-p1)(t-p2)(t-p3)q. Let u in P_9 be killed by E_0, E_1, I_1, I_v, I_b, I_c, E_v, E_b, E_W. The marks are possible if C(u) = 0. This determines C; p1 and p2 remain free, and p3 = C(t b)/C(b) with b = (t-p1)(t-p2)q. So v, b, c, W are arbitrary (up to exceptions).
5. *Then* E_{1/3} (order 8), F1 = I_b - h1 E_W - h2 E_v - h3 I_v and F2 = I_v - k1 E_W (order 9), E_W (order 9), E_v, E_b, E_c (order 10). The node of F1 satisfies a quadratic equation; one root is always 1/3 (in use), the other one is fine.
6. *Solution used* (`search49w.py`, w free; one admissible solution in about 37,000 starts): Lobatto nodes number 1, 3, 4, 8; w = 0.7114335802; d = 0.7655750420. The first part has max abs a = 4.7; the large coefficients come from the second part. s2 and s4 differ by only 0.0008.

## 6. Order 16: 33 stages not reached

- **(K, e) = (6, 7), w = 4, chain of 4: impossible [P].** Let u be the last element of U(7) before the fourth chain stage, v = Ju, and y4 = 1 - d x4. Then v is orthogonal on [0,1] to pi P_3 and (by parts) to (pi (t-y4) P_3)', both in P_7, and v has degree <= 8 and v(1) = 0. If these spaces spanned P_7, v would be a multiple of the Legendre polynomial of degree 8, which is not 0 at 1. So pi a = (pi (t-y4) b)' with a, b in P_3, b != 0. Then pi divides pi'(t-y4)b, so it divides (t-y4)b, so y4 is a mark. (H3) excludes this. [N] The search found exactly such a solution.
- **(7, 6), w = 4, chain of 4, one mark of order 7: impossible [P, with the condition of Section 4].** Second part from a seed of order 4 (11 stages). The same argument, with pi_4 r and (pi_4 r)' added, shows again that y4 is a mark. [N] 7,000 starts, residuals down to 2e-10 only (`search16.py`).
- **(7, 6), w = 3**: one equation more than unknowns (OLD). A generalized seed with the weight (1-s)^(kappa-1) gives one more unknown, and the reduced equations then have real solutions (`search16k.py`). **They are not methods [P]:** for kappa != 0 the last two stages of the seed must both have the node 1, and the division by C-1 fails. For kappa = 0 this is the old system.
- `seednl.py` found two 9-stage methods of order 7 with b2 = b3 = 0 and errors O(h^4) at the stages 4 to 9 (`data/seed7nl.jsonl`). They were meant for the first case.
- Not excluded: other first parts, other sequences of orders in the second part.

**Nodes 0 and 1.** OLD rejects solutions with {s1, s2} = {0, 1}. I tested whether a special seed could save them. It cannot: the entry of m' at the seed's stage is 5 or -14 (e = 7, 8) for every seed, since the coefficient of mu is zero [N, `t01.py`].

The two impossibility arguments above are short and were not checked by anyone else.

## 7. How to continue

1. Independent check of the files, mainly `erk20_49_a.txt` and `erk15_30_b.txt` (removed 2026-12-12; see realization/cleanup/METHODS.md).
2. A proof of Section 4. With 30 stages at order 15, a certificate of existence may be wanted: the free parameters are x1, the nodes s1 of both parts and the seeds; the 9 equations of `res15` in 9 unknowns have a regular solution (Newton's method converges quadratically).
3. Smaller coefficients: every construction has free parameters; only order 15 was scanned (90 choices, `scan15.py`).
4. [H] The same step (one mark of order K) saves nothing at orders 17 to 19: e <= K-1 fails for (7,7) and (8,8), and (9,7) also has 45 stages. At order 18, (8,7), it would need 22 stages with five marks of order 9 and one of order 8.

## 8. Files and commands

Run on the workstation in a copy of this directory, with `../explicit/candidates` copied to `candidates/` and PYTHON set to an interpreter with mpmath, gmpy2, numpy, scipy, numba. `launch.sh CORE LOG script args` starts a job. Output files must not exist.

    refine17.py candidates/red7b_e7K7br0_51.jsonl 2 140
    build17.py data/refined17_2.json data/seed6_free.jsonl 9 0.35 methods/erk17_37_a.txt (removed 2026-12-12; see realization/cleanup/METHODS.md)
    refine.py candidates/red7b_e7K8br0_51.jsonl 13 data/refined18_13.json 140
    build.py data/refined18_13.json data/seed6_free.jsonl 9 methods/erk18_41_a.txt (removed 2026-12-12; see realization/cleanup/METHODS.md)
    refine.py candidates/red7b_e8K8br0_41.jsonl 9 data/refined19_9.json 140
    build.py data/refined19_9.json data/seed8_cv.jsonl 1 methods/erk19_45_a.txt (removed 2026-12-12; see realization/cleanup/METHODS.md)
    refine20.py data/cand20.jsonl data/refined20 140
    build20.py data/refined20_2.json data/seed8_cv.jsonl 1 methods/erk20_50_a.txt (removed 2026-12-12; see realization/cleanup/METHODS.md)
    build49w.py data/cand49w_all1.jsonl 1 data/seed8_cv.jsonl 1 methods/erk20_49_a.txt (removed 2026-12-12; see realization/cleanup/METHODS.md)
    build15.py 1 data/seed4_free.jsonl 1 methods/erk15_30_a.txt (removed 2026-12-12; see realization/cleanup/METHODS.md)
    scan15.py 90 1 methods/erk15_30_b.txt (removed 2026-12-12; see realization/cleanup/METHODS.md)
    -I verify_trees.py methods/FILE STAGES ORDER      (order 20: about 18 minutes, 24 GB cap)
    series_test.py methods/FILE STAGES ORDER

`real.py`, `red7b.py`, `rev2.py`, `marks.py`: copies from `../explicit`. `second.py`, `first.py`: equations and Newton's method. `parts.py`: stages, tests of the parts, Theorem E. `joinlin.py`: joining by linear algebra. `first9w.py`, `prefix.py`: first part of Section 5; the determinant equation in the header of `prefix.py` turned out to be empty (rank 6 for all nodes), so `Fast.p3s` there is meaningless. `build49.py`: only its functions are used. `contin49.py` (rank in Section 5, item 3) and `contin49w.py` (continuation; no path was completed). `search_free.py` (6,7), `diag16.py`: Section 6. `logs/`: output; logs of runs that crashed were deleted. `follow.sh`: recovers the output of a running job.
The log of the tree test for `erk20_50_a.txt` (removed 2026-12-12; see realization/cleanup/METHODS.md) is `logs/trees20_a_full.log`.
