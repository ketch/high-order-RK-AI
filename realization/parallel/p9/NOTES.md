# P(9) >= 3? Two processors at depth 9, linear order 9

Date: 2026-12-11. Research agent for the realization supervisor.
**Checked twice (`../../checks/parallel_p9_a/CHECK.md`, `../../checks/parallel_p9_b/CHECK.md`); corrections applied**
(marked "[corrected, check A/B]"). Check A covered Sections 1 and 3.1 (reductions, complex tableau, the step to the
ideal); check B covered Sections 3 and 4 (real searches, the polished BLOCK points, msolve). See Section 7.
Workstation folder: `rk_par_p9` (in the project account's home); logs and raw points stay there.

**Labels.** [P] proved here by hand (complete argument in this file); [X] exact computation over Q; [M] modulo a
prime; [N] numerical (floating point or high-precision Newton; not a proof of existence or nonexistence);
[H] heuristic or interpretation; [Q] quoted, with location.

**Notation.** As in `../NOTES2.md` and `../PREFIX_LEMMA.md`. An explicit method has stages 1..S, strictly lower
triangular A, weights b, nodes c = A 1, C = diag(c). The level of a stage is the length of the longest dependency
chain ending at it; depth = 1 + largest level. P(p) = least number of processors (stages per step of a schedule)
over methods of classical order p and depth p. "Linear order p" = the caterpillar conditions b w 1 = int_0^1 Q_w for
all words w in the letters A, C with |w| <= p-1 (order p for y' = M(t) y); Q_w is the Picard polynomial
(Q_empty = 1, Q_{Cw} = t Q_w, Q_{Aw} = J Q_w, J = integration from 0). Widths n_1..n_L: numbers of stages on steps
1..L; stage 1 is alone on step 0. "c-free form", start vector xi, LM, screen: Sections 1-2.

## 0. Summary

**P(9) >= 3 is not proved.** Results:

1. **Two exact reductions [P]** (Section 1). (R1) Stage 1 and the row sums can be removed; the nodes become free
   unknowns. (R2) Every schedule with at most 2 stages per step is a special case of the schedule with widths
   (2,2,2,2,2,2,2,2). So "linear order 9 does not fit 9 steps on 2 processors" is the emptiness (over the reals) of
   ONE polynomial system: 144 unknowns (16 nodes, 16 weights, 112 entries of A), 255 equations of degree <= 9.
2. **The system has complex solutions [N, strong]** (Section 3.1). A complex 17-stage tableau with all 256
   caterpillar conditions of order 9 satisfied to 9e-90 (polished at 256 and 320 bits; the stored 85-digit file
   checked by an independent tableau reader to 7.5e-82), depth 9, 2 stages per level, nodes and weights genuinely
   complex (imaginary parts up to 112). Check A refined it quadratically to 3e-630 on all 255 equations and found it a
   smooth point of a 30-dimensional complex component. Consequence [P, given that a complex solution exists]: **no
   Groebner-basis computation on the caterpillar system (*), over Q or modulo all but finitely many primes, can prove
   P(9) >= 3** (the ideal of (*) is not the unit ideal). The suggested route (emptiness of (*) modulo two primes, then
   certification over Q) cannot succeed. A proof must use that the tableau is real, or use order conditions beyond
   the linear ones: the complex tableau has linear order 9 only and already fails a classical condition of order 5
   (b (Ac)^2 - 1/20 = -5.9e-4 + 3.5e-3 i, check A), so whether the classical order-9 system has complex solutions is
   not known. [corrected, check A: the first version did not restrict this to the linear-order system]
3. **Where the real obstruction sits [N]** (Sections 3.2-3.3). Real solutions appear at once if C may be a real 2x2
   block on each level: 22 of 28 LM runs succeeded, and in every one of the 17 points that converged to 2.5e-12 or
   better, some level has a block with complex-conjugate eigenvalues or a Jordan block (two near-Jordan cases
   polished at 256 bits became exactly nilpotent level-1 blocks); no regular point with all eigenvalues real and
   distinct was found. Likewise, if the start vector of the words is
   free (row-sum condition dropped), every regular solution has a level-1 stage with c = 0 and nonzero start
   component, the limit of a stage with node epsilon -> 0 and coefficients of size 1/epsilon. So the real solutions
   of the closure all lie on the boundary of the set of real methods: confluent stages (Jordan blocks), stages that
   evaluate derivatives, or complex node pairs. This explains the "coalescing border points" of rounds 1 and 2 and
   of this round (0 regular real solutions in 48 starts at depth 9; the 4 best points have node gaps 1e-15 or a node
   1e-10 and stall).
4. **Direct Groebner bases are out of reach anyway [M attempt]** (Section 4): msolve on the 144-unknown system was
   killed by the out-of-memory killer at its scope's memory cap after 2.4 min (cap 30 GB per my launch record; see
   Section 4) [corrected, check B]; even the elementary empty case (one stage per level, 44 unknowns) used 25 GB
   in 20 min without finishing. Calibration: small empty systems (p = 5, 6, 7, up to 41 unknowns, including the p = 7
   profile (1,1,1,1,1,3) excluded by the prefix lemma) give [1] in under 40 s.
5. [H] What a proof needs: a real-algebraic (sign or positivity) argument that forces, on some level, the two nodes
   to coincide (with a Jordan coupling) or to be non-real, or a level-1 node to vanish with infinite coefficients.
   Neither the stage counts nor exact values on windows of levels (`../NOTES2.md`, Lemma 3.6) nor any computation
   over a field on the linear-order system (*) can do it [corrected, check A: restricted to (*)]. A plausible model is the real-rootedness argument for Gauss quadrature; see Section 5.

## 1. Two reductions [P]

**(R1) c-free form.** Let an explicit method have stage 1 alone on level 0 (WLOG, `../PREFIX_LEMMA.md`, Notation).
Every word column w 1 with w nonempty equals w' c with w = w'C or w = w'A, since A 1 = c = C 1. In b w' c, stage 1
never contributes: c_1 = 0 and stage 1 has a zero row, so (w'' c)_1 = 0 for every word w''. Column 1 of A enters
only through c = A 1. Hence linear order p is equivalent to: b_1 = 1 - sum_{i >= 2} b_i, a_i1 = c_i - sum_{j >= 2}
a_ij, and

    b' w c' = int_0^1 Q_{wC}    for all words w with |w| <= p-2,                                   (*)

where primes denote restriction to stages 2..S and c' is a vector of free unknowns (it is both the diagonal of C'
and the start vector). There are 2^(p-1) - 1 equations (*): 255 for p = 9. Conversely every solution of (*) gives a
tableau of linear order p by the two formulas, with the same schedule. QED. (Checked numerically: `check_full.py`
rebuilds the full tableau from a c-free point and evaluates all 511 words in the original form; on the depth-10
control k11 it gives 6.6e-13 at the float64 point.)

In the relaxations below the start vector is written xi (xi = c for methods).

**(R2) One schedule suffices.** A schedule with n_k <= 2 stages on step k (k = 1..8) can be padded to n_k = 2 by dummy
stages with zero row, zero column and zero weight; the elementary weights do not change. So if (*) has no real
solution with widths (2,2,2,2,2,2,2,2) and a_ij free whenever step(j) < step(i), no method of linear order 9 runs in
9 steps on 2 processors, and then none of classical order 9 does. Profiles and dependency patterns are special cases
(useful only to make smaller systems). Of the 256 width profiles, the prefix lemma leaves 210 (48, 69, 56, 28, 8, 1
with 11..16 stages besides stage 1). QED. (The padded dummy stage d has c_d = 0, so (w c)_d = 0 for every word, a zero
column, and b_d = 0, so it contributes nothing; the merge of step-0 stages into stage 1 is the normalization n_0 = 1
of `../PREFIX_LEMMA.md`, Notation [added after check A]. The implication is one-directional: a real solution of (*)
has linear order 9 only, so it would not show P(9) = 2.)

Size of the single system: 16 nodes, 16 weights, 4 entries of A for each of the 28 ordered pairs of steps: 144
unknowns, 255 equations, degrees up to 9.

## 2. Programs

- `cfree.jl`: the model (*) with options XIFREE (xi free), JORDAN (C = [c1 0; e c2] on each level), BLOCK (C = any
  real 2x2 block per level), XICV (xi = C v, v free: with BLOCK this is exactly "a real method up to a change of
  basis inside each level", see Section 3.2), COMPLEX (complex unknowns as real and imaginary parts), REALC (complex
  A and b, real nodes); filters AMIN/AMAX/CMAX on the number of letters A and C (relaxations; not used for results).
- `relax.jl`: random-start search, NonlinearSolve `LevenbergMarquardt()` (project default) with a ForwardDiff
  Jacobian; "nodes" starts (nodes spread by step, rows of A spread evenly plus N(0, 0.3^2) noise) or "gauss" starts.
  LM success: max relative residual < 1e-10 and max coefficient < 1e4. Not the fast project kernel: the system has
  only 255 words (1-15 s per real start, about 60 s per complex start), and the variants above were simpler with
  automatic differentiation.
- `screen.jl`: float64 Gauss-Newton with a truncated-SVD minimum-norm step; regular solutions drop to about 1e-14 in
  one or two steps, border points stall. `polish_cf.jl`: BigFloat Gauss-Newton (truncated pivoted QR). `convert.jl`: BLOCK point -> actual tableau (diagonalize
  each level, rescale); `discbig.jl`: level discriminants of a BigFloat BLOCK point.
- `classify.jl`, `degen.jl`, `where.jl`, `blockinfo.jl`, `show_jx.jl`: structure of relaxed points.
- `check_full.py` (c-free point -> full tableau -> all 511 words, mpmath), `check_tab.py` (reads a tableau file,
  all caterpillar words through order p+1, levels; positive controls: `../methods/s11_p8lin_*_k42.txt` gives 7e-40
  through order 8 and 1.0 at order 9; `s19_p9lin_d10_*_k38.txt` gives 1.6e-39 through order 9), `write_full.py`.
- `gen_ms.py`: the system (*) as an msolve file over GF(P), fully expanded, coefficients reduced mod P, asserted free
  of parentheses (CLAUDE.md caveats). `ms_ctrl.sh` (laptop controls), `msrun.sh` (workstation).

## 3. Numerical results

### 3.0 The real system (*) [N]

| problem | starts | LM successes | screen |
|---|---|---|---|
| control: linear order 8, depth 8, widths 2^7 | 52 | 35 | not screened |
| control: linear order 9, depth 10, widths 2^9 | 38 | 14 | 6 screened: 1 regular (k11: 2.8e-14; full tableau 6.6e-13, depth 10, 2 per level), 5 stall (node gaps 1e-16 to 6e-5) |
| **linear order 9, depth 9, widths 2^8** | 48 | 4 | all 4 stall (1e-10 to 2.6e-10): node gap 2e-15 (k21, k33) or a node of size 2e-10 to 4e-4 (k25, k31) |

So again no real two-processor solution at depth 9 (rounds 1-2: 234 linear and about 550 classical starts).

Check B's independent search [N] (full-tableau formulation, MINPACK LM, analytic Jacobian): depth 9, 36 starts, none
below 1e-8; the four best runs, continued for 48,000 evaluations, approach the boundary (a level-1 node drifts to 0,
e.g. 7.0e-3 -> 8.7e-4, residual falling roughly like its square, coefficients growing), and Gauss-Newton from the
endpoints fails. Control at depth 10: 5 of 36 starts converged; two were polished to 1.2e-73 and 3.5e-77 and stored in
`../../checks/parallel_p9_b/methods/`. The control has 36 more unknowns, so the comparison is suggestive only.

### 3.1 Complex solutions [N]

`COMPLEX=1`, 288 real unknowns, 510 real residuals. 47 starts (nodes seeds 1, 2, 3; gauss seed 1), 4 LM successes;
the other near misses stall (node gaps 1e-11 to 1e-4, or a level-1 node of size 5e-13 as in Section 3.3). **Seed 2,
k18 converged**: float64 screen 2.0e-11, 6.4e-12, 3.3e-14; BigFloat (256 bits) slow decrease 2.5e-12 -> 7e-16 over 28
steps, then 6.6e-25, 3.1e-41 (quadratic); numerical rank of the Jacobian 228 of 288 (a complex family of dimension
about 30). Independent check `check_full.py` at 80 digits: max relative defect 3.1e-41 over all 511 words of
length <= 8, |A 1 - c| = 2e-79, levels [0,1,1,2,2,...,8,8], depth 9, 2 stages per level; nodes are genuinely complex
(level 1: 0.0018-0.0307i and 0.0426+0.0454i; smallest |c| 0.0075, smallest same-level node gap 0.036, max |imag| of
A 112). Continued at 320 bits: 3.1e-41 -> 2.0e-57 -> 1.4e-73 -> 9.1e-90 with max |z| unchanged (74.2) (a steady
decrease by about 1e-16 per step rather than quadratic, presumably because of the truncated QR on a rank-deficient
Jacobian; that this indicates a nearby solution was a heuristic argument [H]). Check A settled it [N]: square Newton
on a 114 x 114 slice with all 255 equations evaluated converges quadratically, 8.3e-83 -> 3.3e-165 -> 3.5e-317 ->
2.9e-630 (650 digits), to a point 4.5e-83 from the file point; the Jacobian has rank exactly 114 of 144 (complex;
pivot 114 = 3.8e-10, pivot 115 = 1e-651); solutions persist when all 30 slice coordinates are perturbed (local
dimension 30, smooth point); two real depth-9 near-misses of Section 3.0 used as negative controls stall at 5.3e-13
and 1.3e-12 under the same procedure. Refined tableau: `../../checks/parallel_p9_a/methods/`
[corrected, check A]. Stored: `methods/s17_p9lin_d9_w22222222_complex_k18.txt` (full tableau with stage 1, lines
"a i j Re Im", "b i Re Im", 85 digits). Independent check of that file with `check_tab.py` (reads only the tableau):
caterpillar defects through order 9 below 7.5e-82, order 10 violated (1.07), levels [0,1,1,2,2,...,8,8], depth 9.

Consequence [P, conditional on the existence of one complex solution]: the ideal generated by (*) is not the unit
ideal in Q[unknowns]; a Groebner basis over Q is not [1], and modulo a prime it is [1] for at most finitely many
primes (a variety defined over Q with a point over C has points over the algebraic closure of GF(P) for almost all
P; check A gives the argument through the denominators of a Groebner basis over Q and its cofactors). So emptiness
of (*) cannot be shown by Groebner bases, Nullstellensatz certificates or any argument valid over C or over finite
fields. This concerns (*) only: P(9) is defined with classical order 9, and the complex tableau fails a classical
condition of order 5 (check A, 90 digits: b (Ac)^2 - 1/20 = -5.9e-4 + 3.5e-3 i; b A (Ac)^2 - 1/120 = -5.1e-4 + 9.3e-4 i
at order 6). A proof of P(9) >= 3 must therefore use that the tableau is real or use the non-caterpillar conditions
[corrected, check A].

Making the complex solution a proof of existence would need an interval certificate for a positive-dimensional
solution set of an overdetermined system (not done).

### 3.2 Real 2x2 blocks: the real closure [N]

With BLOCK=1 and XICV=1, the unknowns are A, b, v and on each level a real block C_L = [c1 f; e c2], start vector
xi = C v. If every block has real distinct eigenvalues (discriminant (c1-c2)^2 + 4ef > 0), a change of basis inside
each level (which keeps the schedule) makes C diagonal, and xi_i = lambda_i v'_i; if moreover v'_i != 0 where
lambda_i != 0, rescaling stage i by v'_i gives xi = c, i.e. an actual real method by (R1). A block with negative
discriminant is a complex-conjugate pair of nodes; zero discriminant with (e, f) != 0 is a Jordan block (two
coalescing stages).

Result (28 starts, `outbv/`, stopped early): 22 LM successes. Relative discriminant = discriminant /
(|c1| + |c2|)^2. Each of the 17 points with residual <= 2.5e-12 has a level with a negative relative discriminant
(complex pair: k1 L1 -0.76, k15 L1 -0.28, k19 L1 -0.012, k21 L1 -2e-5 and L7 -5.6e-3, k24 L2 -1.2, k2 L2 -1.7e-3,
k12 L2 -5.8e-3, k6 L6 -0.021, k26 L4 -4.2e-4, k4, k18) or one of absolute value <= 3e-7 (Jordan block or nearly:
k3, k5, k7, k16, k17, k23). The points whose discriminants are all clearly positive (k0, k8, k9, k10, k13; residuals
5e-11 to 5e-9) stall in the Newton screen (1.4e-10 to 1.6e-8): not solutions. The near-Jordan cases k17 and k23
(Newton-regular to 4.6e-14 and 3.1e-13) were converted to actual real tableaux (`convert.jl`: diagonalize, rescale):
their two level-1 nodes are +-7e-7 and +-6e-7, i.e. both coalesce with the node 0 of stage 1, and the coefficients
are 7e5 and 5e7. Polishing k17 and k23 in the BLOCK form at 256 bits (`polish_cf.jl`, residual 1.5e-75 for both,
max |z| 4.1 and 18.5) settles it (`discbig.jl`): the level-1 block becomes nilpotent, trace 3e-73 and 3e-75,
determinant -4e-75 and 4e-77, discriminant 2e-74 and -2e-76, while the block itself stays of size 0.026 (k17:
e = -0.026, f = 6.1e-5) and 0.088 (k23: e = -0.047, f = 0.042) [corrected, check B: the first version said that e, f
stay of size 0.03-0.05, which holds for k23 only]. So the +-7e-7 were
the square-root splitting of an exact nilpotent Jordan block by float64 noise. These are border points of the kind
of Section 3.3: a confluence of the two level-1 stages with the node 0 of stage 1 (in the limit, stages that
evaluate first and second derivatives), not real methods.

Check B confirmed and strengthened this [N]: refined at 512 bits (residuals 2.3e-151 and 1.2e-141), the level-1
blocks stay nonzero (B_1 of size 0.026, 0.088) and nilpotent (trace, determinant and B_1^2 at the residual level),
levels 2-8 have positive discriminants; after 10 random perturbations (relative 1e-6 and 1e-3) all runs re-converge
to limits with a nilpotent nonzero level-1 block. Check B also gave the argument [P, given the numerical B_1 != 0,
B_1^2 = 0] that such a point enters only through one vector xi_L1 with "node" 0, i.e. it is the closure point "level-1
node 0 with nonzero start component" of Section 3.3, and is not equivalent (by a change of basis within each level)
to a real method.

**Summary of the real closure [N]:** in all regular points examined (17 BLOCK points, 15 XIFREE points, 45
XIFREE+JORDAN points, 11 JORDAN points; polished in BigFloat where stated), the tableau is not equivalent to a real
method: some level carries a complex-conjugate pair of nodes, or a Jordan block, or level 1 is confluent with stage 1
(c = 0 with nonzero start component, or a nilpotent level-1 block).

### 3.3 Free start vector and Jordan blocks [N]

| relaxation | starts | LM successes | what the regular solutions look like |
|---|---|---|---|
| XIFREE (xi free, C diagonal) | 33 | 20 | all 15 points with residual < 1e-12: a level-1 stage with c below 1e-6 (mostly 1e-11 to 1e-14) and xi of order 0.01-0.4 (sometimes both level-1 stages) |
| JORDAN (C_L = [c1 0; e c2], xi = c) | 27 | 11 | after diagonalizing: again a level-1 stage with c about 1e-11 and xi != 0; 4 of 5 screened are regular (to 6e-15) |
| XIFREE + JORDAN | 55 | 45 | each regular point has a level-1 (sometimes level-2) stage with c about 0 and xi != 0, or a level with node gap about 1e-6 and coupling e about 0.05 (a Jordan block) |

A stage with c_i = 0 but xi_i != 0 on level 1 is the limit, as epsilon -> 0, of an ordinary level-1 stage with node
epsilon rescaled by 1/epsilon: its outgoing coefficients a_ji grow like 1/epsilon, and it evaluates (in the limit) a
derivative of the right-hand side. In the actual system these points are at infinity.

### 3.4 Complex A and b with real nodes (REALC)

Only 3 starts (80 s each) before I stopped the run: no success (best 3.0e-9). This test (is the obstruction in the
nodes alone?) is open.

## 4. Groebner bases [M attempts]

msolve (workstation build from current source, `-t 1 -g 2`, characteristic 65521), all inputs from `gen_ms.py`:

| system | unknowns | expected | result |
|---|---|---|---|
| p = 5, widths (1,1,1,1) | 14 | empty (5 stages < S_lin(5)) | [1], 0.05 s (laptop) |
| p = 6, widths (1,1,1,1,1) | 20 | empty | [1], 0.24 s |
| p = 7, widths (1,1,1,1,1,1) | 27 | empty | [1], 9.8 s |
| p = 7, widths (1,1,2,1,1,1) | 34 | empty (8 stages; SP count 9) | [1], 18 s |
| p = 7, widths (1,1,1,1,1,3) | 41 | empty (prefix lemma) | [1], 38 s |
| p = 5, widths (2,1,1,1), (1,2,1,1); p = 6, (1,1,1,2,1), (2,1,1,1,1) | 19-26 | nonempty, positive-dimensional | timeout 50 s (expected) |
| p = 8, widths (1,1,1,1,1,1,2) | 43 | empty (9 stages; SP count 10) | killed at 8 GB after 2.8 min; rerun at 30 GB: 24 GB RSS after 20 min, stopped |
| p = 9, widths (1,...,1) | 44 | empty (9 stages; SP count 12) | 25 GB RSS after 20 min, stopped |
| **p = 9, widths (2,...,2)** | **144** | ? (has complex points, Section 3.1) | **killed by the out-of-memory killer after 2.4 min** |

Sources [corrected, check B]: the stored `.log` and `.out` of the 144-unknown run are empty. The kill is recorded
only by the systemd journal of its scope (started 15:12:02, "killed by the OOM killer" 15:14:21, 2 min 21.9 s CPU)
[Q: `journalctl --user`]. The cap of 30 GB is from my launch (environment MEM=30G passed to `run.sh`, which sets the
scope's MemoryMax; the launch line itself shows only `ulimit -v 60000000`, a 60 GB virtual-memory cap) and from my own
launch record in the workstation folder `rk_par_p9`; it is not in the journal lines. The resident sizes of the two scaling runs (24 and 25
GB after 20 min) are from `ps` while they ran, not from a log. The other rows: logs in `ms/` (laptop) and
`rk_par_p9/ms/`.

Check B reran controls [M]: the p = 6 and p = 7 empty files of this note give [1] again with the current msolve, its own
full-tableau formulation gives [1] at p = 5, 6 (p = 7 not finished in 20 min, so the c-free form is much easier for
msolve), and a nonempty control (p = 4, widths (1,1,1), the RK4 family) gives a basis other than [1] in both
formulations (it contains the relation c_4 = 1).

For the FUTURE_TASKS memory list: the 144-unknown run is not worth repeating with more memory, because the system has
complex solutions (Section 3.1), so its basis is not [1].

## 5. What is open, and a suggestion [H]

- P(9) >= 3 is open. It follows if (*) at widths 2^8 has no real solution; the converse fails, since a real
  solution of (*) has only linear order 9 [corrected, check A: the first version said "equivalently"]. "(*) has no
  real solution" is exactly the linear-order version of P(9) >= 3. Numerically it looks true: no real
  regular solution in any search, while the complex and the real-block closures have many.
- Since the obstruction is real, the natural tools are sign arguments. In Gauss-type quadrature, too many conditions
  for too few nodes force nodes that are complex or coincide; Section 3.2 shows exactly this pattern, but on a level
  that varies between solutions (levels 1, 2, 6, 7, 8 seen). A proof might look for a quantity that must be <= 0 for
  some level, e.g. a discriminant of a quadratic satisfied by the two nodes of a level, expressed through the
  conditions. I did not find one.
- A smaller test case for such an argument would help: the same phenomenon at lower order with a weighted or
  restricted problem. The prefix problems are feasible on 2 processors (`../NOTES2.md` Section 5), so the smallest
  case is not a prefix.
- Positive-dimensional complex solution sets make interval certification of the complex solution awkward; not needed
  for the question.

- Context (added after the checks): P(9) <= 3 is now exact (FINDINGS 201, truncated GBS extrapolation), and odd-step
  GBS gives P(p) <= ceil(p/4) for odd p, in particular P(11) <= 3 (FINDINGS 204). So the open question here is only
  whether P(9) = 2 or 3.

## 6. Files

This folder: `NOTES.md`; programs listed in Section 2; `inspect.py` (quick look at stored depth-p tableaux: D(1)
residual, stage orders); `ms/` (laptop msolve control inputs and outputs, small); `ws_jx/` (copies of a few
workstation points, used for the checks above); `methods/` (the complex tableau); `ws_scripts/` (workstation
launchers).
Workstation `rk_par_p9/`: `logs/`, `out*/` (points), `ms/` (msolve inputs, the 144-unknown input is 10.7 MB),
`pids.txt`.

## 7. Checks

- `../../checks/parallel_p9_a/CHECK.md` (checker A; Sections 1 and 3.1): (R1) and (R2) correct [P], with own proofs;
  the complex tableau confirmed with an own evaluator (300 digits) and an own Newton iteration (quadratic to 2.9e-630,
  rank 114 of 144, smooth 30-dimensional component); the step to "the ideal of (*) is not the unit ideal, and not
  modulo all but finitely many primes" correct [P given N]. Corrections applied: the consequence restricted to the
  linear-order system (the complex tableau fails classical order 5); "equivalently" in Section 5 replaced by the
  one-directional implication; the heuristic for the 320-bit polish replaced by check A's quadratic convergence;
  a line added to (R2).
- `../../checks/parallel_p9_b/CHECK.md` (checker B; Sections 3 and 4): the polished k17 and k23 confirmed at 512
  bits and under perturbation to be nilpotent level-1 blocks (closure points, not methods); own depth-9 search (0 of
  36) with a depth-10 control (5 of 36); msolve controls reproduced. Corrections applied: sizes of e, f for k17
  (Section 3.2); the source of the out-of-memory kill and of the 30 GB figure (Section 4).
