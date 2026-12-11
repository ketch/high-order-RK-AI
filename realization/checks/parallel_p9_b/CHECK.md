# Check B of `realization/parallel/p9/NOTES.md` (Sections 3 and 4)

Date: 2026-12-11. Checker B, for the realization supervisor. Scope given in the task: the numerical Section 3
(in particular the polished points k17 and k23 of Section 3.2 and the search on the real system, Section 3.0) and the
Groebner Section 4. Not checked here: the complex solution of Section 3.1, the counts of the XIFREE / JORDAN tables of
Section 3.3, the classification of the other 15 BLOCK points, Section 1 (reductions R1, R2) and Section 5.

**Labels.** [P] proved here (argument given); [X] exact over Q; [M] modulo a prime; [N] numerical; [H] heuristic or
interpretation; [Q] quoted (location given).

**Notation.** As in the note. S = 16 "c-free" stages (stage 1 removed), two per level, levels 1..8; stages 2k-1, 2k
are on level k. In the BLOCK form the node matrix Cm is block diagonal with level-k block B_k = [d_{2k-1} f_k;
e_k d_{2k}], the start vector is xi = Cm v, and the conditions are b' W xi = tau(W) for the 255 words W in the letters
A', Cm with |W| <= 7, where tau(W) = int_0^1 (W applied to t), C acting as multiplication by t and A as integration
from 0. "Nilpotent" means B_1^2 = 0, i.e. trace and determinant of B_1 vanish. In my full-tableau formulation
(search, msolve) the method has stage 0 alone on level 0, unknowns a_ij (level(j) < level(i), column 0 included) and
all b_i, nodes c = A 1 computed, and conditions b W 1 = int_0^1 (W applied to 1) for the empty word and the words
W = W'C with |W'| <= p-2 (2^(p-1) conditions).

## Verdict: **holds with corrections** (for the parts checked; both corrections are minor)

The note's statements in my scope are confirmed or consistent with what I found; the corrections are minor:

1. Section 3.2 says that at the polished k17 and k23 points "e, f stay of size 0.03-0.05". For k23 this is right
   (e = -0.047, f = 0.042); for k17, e = -0.026 and f = 6.1e-5 [N]. Nothing depends on this.
2. Section 4: the stored output of the 144-unknown msolve run on the workstation is empty (`ms/p9_w22222222_P65521.ms.log`
   and `.out` have size 0). The kill is confirmed by the systemd journal (unit started 15:12:02, "killed by the OOM
   killer" at 15:14:21, 2 min 21.9 s CPU) [Q: `journalctl --user` of the scope]; the 30 GB figure is not recorded in
   any file I found (the launch line shows `ulimit -v 60000000`; the MemoryMax of the scope is not in the journal
   lines). Suggest the note record where the 30 GB comes from, or say "killed by the out-of-memory killer at the
   scope's memory cap after 2.4 min".

## 1. The polished points k17 and k23 [N]

Own code: `chk_block.jl` (model written from the note's description; only the storage order of the 176 unknowns
was taken from `p9/cfree.jl`). Read from copies of the workstation files `outbv/k17.txt.polished` and
`outbv/k23.txt.polished` (SHA-256 3202126b... and c3c08d0a...; the originals were not modified).

| | k17 | k23 |
|---|---|---|
| residual as read (my model, 512 bits) | 1.52e-75 | 1.53e-75 |
| level-1 block as read: trace, det, disc | 3.1e-73, -4.4e-75, 1.8e-74 | 2.8e-75, 4.1e-77, -1.7e-76 |
| entries: d_1 = -d_2, e_1, f_1 | 1.256e-3, -0.0260, 6.1e-5 | 4.409e-2, -0.0466, 0.0417 |
| norm of B_1 (Frobenius) | 0.026 | 0.088 |
| refined at 512 bits (own damped Gauss-Newton): residual, distance moved | 2.3e-151, 7.0e-73 | 1.2e-141, 1.5e-72 |
| after refinement: trace, det, norm of B_1^2 | 1.5e-149, -2.1e-151, 4.8e-151 | -2.4e-141, -3.7e-143, 2.2e-142 |
| levels 2-8 | discriminants all positive (relative 1.2e-3 to 0.34) | all positive (relative 8.2e-4 to 0.24) |
| Jacobian rank (float64 copy, tol 1e-10 s_1) | 96 of 176 | 85 of 176 |

The trace, determinant and discriminant as read agree with the note's numbers. Under refinement from 250 to 500 bits
they fall together with the residual, while B_1 itself stays of size 0.026 / 0.088: the level-1 blocks are nilpotent
to the working precision, and this is stable under further refinement.

**Stronger local test.** If nilpotency were only an accident of where the polish landed on the (80- to 90-dimensional)
solution set, a random perturbation followed by re-convergence would land on points with trace of the size of the
perturbation. I perturbed each refined point by random relative perturbations (3 of size 1e-6, 2 of size 1e-3) and
re-converged with my own adaptive Levenberg-Marquardt at 512 bits. All 10 runs converged (residuals 5e-141 to 7e-154;
distances moved 8e-6 to 3.4e-2), and in every limit the level-1 block is again nilpotent (|trace| <= 4.6e-139,
|det| <= 6.5e-141), with B_1 of unchanged size, and levels 2-8 with positive discriminants (`logs/blk_*.log`). So,
near these two points, the real solutions of the BLOCK system appear to lie in the set where B_1 is nilpotent [N, 10
local samples per the two points; not a proof].

**They are not real methods.** [P, given the numerical B_1 != 0, B_1^2 = 0] No c-free stage lies below level 1, so
the level-1 part of A'x is zero for every x, and the level-1 part of Cm x is B_1 x_L1. Hence the level-1 part of W xi
is B_1^k xi_L1 if W = Cm^k and zero otherwise; with xi_L1 = B_1 v_L1 and B_1^2 = 0, only xi_L1 itself survives, and
B_1 xi_L1 = 0. The level-1 stages therefore enter only through one vector u = xi_L1 with "node" 0: the point is
equivalent to the closure point "level-1 node 0 with nonzero start component" of the note's Section 3.3. Numerically
[N]: xi_L1 has norm 0.044 (k17) and 0.038 (k23); |B_1 xi_L1| = 7e-21 and 1e-18 (float64 copy); replacing B_1 by 0 and
keeping xi_L1 leaves the residual at 1e-15; removing xi_L1 raises it to 1.0. In an actual method a level-1 stage
has row (c_i) only, so node 0 forces a zero start component (xi = c); and a nonzero nilpotent block cannot be made
diagonal by a change of basis within the level. So neither point is equivalent (by a change of basis within each
level, which is the note's notion) to a real method. I also confirmed from the float64 files `outbv/k17.txt` and
`k23.txt` that the level-1 eigenvalues were +-7.2e-7 and +-6.2e-7, as the note says.

## 2. Own search for real depth-9, two-processor tableaux of linear order 9 [N]

Own code `search.py`: full-tableau formulation (above), analytic Jacobian, scipy MINPACK Levenberg-Marquardt
(`method='lm'`, MINPACK scaling), up to 4000 evaluations plus up to 4 more rounds of 4000 while the residual keeps
halving; two start types alternating ("nodes": nodes spread by level, rows with noise; "rand": entries N(0, 0.25^2)).
Not the project's fast kernel or NonlinearSolve: a different solver and formulation were the point of an independent
check, and at 145-181 unknowns and 256 conditions the cost (40-250 s per start) was not limiting. Cores 57 and 45.

| problem | unknowns | starts | residual <= 1e-15 and Gauss-Newton screen stable | best of the rest |
|---|---|---|---|---|
| depth 10 (control), 19 stages, 2 per level | 181 | 36 | **5** (k0, k2, k12, k20, k28) | 6.6e-10 |
| **depth 9**, 17 stages, 2 per level | 145 | 36 | **0** | 1.2e-8 |

- Control: k0 and k12 polished in BigFloat (256 bits, `polish_full.jl`) to residuals 1.2e-73 and 3.5e-77 in 4-5
  steps, largest coefficient 0.47 and 0.38, nodes on every level separated by at least 0.077 and 0.055, smallest node
  0.027 and 0.019. Checked by the note's independent tableau reader `p9/check_tab.py` (all caterpillar words through
  order 9, including words ending in A): defects <= 1.2e-73 and 2.2e-77, order 10 fails (0.34, 0.19), levels
  [0,1,1,...,9,9], depth 10, 2 stages per level. Stored in `methods/`. k20 has two equal level-1 nodes (gap 1e-14):
  two identical stages, i.e. a method with one stage on level 1.
- Depth 9: all 36 runs ended with residuals 1.2e-8 to 1.7 (none below 1e-8). The four best ("nodes" starts k22, k14,
  k34, k24) were continued for 48,000 evaluations each (`followup.py`, `logs/follow_d9.log`). In each, the residual
  keeps falling slowly (to 3.1e-9, 4.4e-9, 7.8e-9, 8.8e-9) while one level-1 node drifts to 0 (k22: 7.0e-3 -> 8.7e-4;
  k14: 3.6e-3 -> 6.8e-4; k34: 4.5e-3 -> 7.3e-4; k24: both level-1 nodes and one level-2 node decrease together, to
  5.9e-3, 1.1e-2, 3.4e-3) and the largest coefficient grows (k22: 0.95 -> 4.0). For k22 the residual falls roughly
  like the square of the smallest node. Gauss-Newton from the endpoints fails (1.6e-7 to 5e-5). This is the same
  picture as the note's: the runs approach the boundary where a level-1 node vanishes with a nonzero start component
  (derivative evaluation), not a regular real solution [N, H].

So: my search agrees with the note (0 regular real solutions at depth 9; 0/36 here, 0/48 there), and the positive
control at depth 10 succeeds with the same code (5/36 here; the note had 1 regular out of 6 screened). The control
problem has 36 more unknowns, so the comparison is suggestive, not a calibrated test of the depth-9 problem; random
least-squares searches in this project have missed existing methods before (REVIEW.md, T1; FINDINGS 26 vs 31).

## 3. msolve controls [M]

msolve built from current source (laptop Homebrew HEAD-f5216f9; workstation `rk_msolve/inst` -> `inst_master`), `-t 1
-g 2`, characteristic 65521; inputs fully expanded, coefficients reduced mod P, asserted free of parentheses. My
generator `gen_full_ms.py` uses the full-tableau formulation (not the note's c-free form), so it also tests (R1).

| system | formulation | unknowns, equations | expected | result | where, time, memory |
|---|---|---|---|---|---|
| p = 6, widths (1,1,1,1,1) | note's file `p9/ms/p6_w11111_P65521.ms` | 20, 31 | empty | **[1]** | workstation 0.4 s, 44 MB; laptop < 1 s |
| p = 6, widths (1,1,1,1,1) | mine, full | 21, 32 | empty | **[1]** | workstation 5.4 s, 0.27 GB; laptop 3 s |
| p = 7, widths (1,1,1,1,1,1) | note's file `p9/ms/p7_w111111_P65521.ms` | 27, 63 | empty | **[1]** | workstation 16.8 s, 0.62 GB; laptop 10 s (note: 9.8 s) |
| p = 7, widths (1,1,1,1,1,1) | mine, full | 28, 64 | empty | no answer: 20 min time limit | workstation |
| p = 5, widths (1,1,1,1) | mine, full | 15, 16 | empty | **[1]** | workstation 0.08 s; laptop < 1 s |
| p = 4, widths (1,1,1) (RK4 family) | mine, full | 10, 8 | nonempty | **not [1]**: a basis of about 127 polynomials, containing a3_0 + a3_1 + a3_2 - 1 (c_4 = 1) | workstation 0.05 s; laptop < 1 s |
| p = 4, widths (1,1,1) | note's generator `p9/gen_ms.py` | 9, 7 | nonempty | **not [1]** (contains c3 - 1, the same c_4 = 1 in its indexing) | workstation 0.04 s |
| p = 4, widths (2,1,1); p = 5, widths (1,1,1,1,1) | mine, full | 14, 8; 21, 16 | nonempty, positive-dimensional | killed by the out-of-memory killer at the 16 GB cap after 11 and 19 min | workstation |

As a check of my generator, the classical RK4 tableau, reduced mod 65521, satisfies all 8 equations of the
p = 4 (1,1,1) system [X/M: exact substitution mod P]. So: the empty controls give [1] with the current msolve in both
formulations (where they finish), the note's p = 6 and p = 7 files reproduce [1], and the small nonempty control
gives a basis other than [1] in both formulations, so a [1] answer is not produced indiscriminately. My full
formulation is much harder for msolve than the note's c-free form (p = 7: no answer in 20 min against 17 s), which
supports the note's choice of the c-free form for these computations. The positive-dimensional nonempty systems with
a level of width 2 did not finish either in the note (50 s limit) or here (16 GB cap); they are only controls and are
not worth rerunning with more memory.

I did not rerun the 144-unknown system (the note's own reasoning applies: it has complex points, Section 3.1, so its
basis is not [1], and the run needs more than 30 GB).

## 4. What the evidence supports

- [N] The two near-Jordan BLOCK points k17 and k23 are, to 140-150 digits, points with a nilpotent nonzero level-1
  block, and so are all nearby solutions I reached from 10 random perturbations; they are equivalent to the
  "node 0 with nonzero start component" closure and are not real methods. The note's Section 3.2 statement holds.
- [N] An independent search (other formulation, other solver) finds no real two-processor solution of linear order 9
  at depth 9 in 36 starts, while finding 5 regular ones at depth 10 in 36 starts; the best depth-9 runs drift to a
  vanishing level-1 node. This agrees with the note's Sections 3.0 and 3.3.
- [M] The note's p = 6 and p = 7 empty controls reproduce [1] with the current msolve build (also in my own full
  formulation at p = 5, 6), and a nonempty control (p = 4) gives a basis other than [1] in both formulations.
- None of this proves P(9) >= 3, and the note does not claim it. Numerical searches cannot exclude real solutions
  elsewhere; the evidence is that the real solutions of the relaxed systems found so far lie on the boundary
  (confluent, derivative-type or complex-pair), which is the note's [N]/[H] reading.

## 5. Files and reproduction

This folder: `chk_block.jl` (task 1), `search.py`, `followup.py`, `polish_full.jl` (task 2), `gen_full_ms.py`, `ms/`
(inputs and outputs; task 3), `methods/` (two depth-10 control tableaux, 80 digits), `logs/` (all run logs),
`ws_scripts/` (workstation launchers and the PID record), `NOTES.md`.

- Task 1: `julia --project=<env with ForwardDiff> chk_block.jl k17.txt.polished 512 12 3 1e-6 11` (and `... 2 1e-3 12`).
- Task 2: `python3 search.py 9 8 36 1 out_d9`, `python3 search.py 9 9 36 2 out_d10`, `python3 followup.py 9 8 1 12
  out_d9_long 22 14 34 24`, `julia polish_full.jl 9 9 out_d10/p9_L9_s2_k0.txt 256 15`.
- Task 3: `python3 gen_full_ms.py p widths 65521 out.ms`, then `msolve -t 1 -g 2 -f out.ms -o out.out`.

Workstation folder `rk_chk_p9_b` (project account's home): copies of the polished points, refined points
(`pts/*.chkB512`), search endpoints (`out_d10/`, `out_d9_long/`).
