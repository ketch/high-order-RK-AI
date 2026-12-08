# Fewer stages than Zhang's explicit methods at orders 15 to 20: candidates, no method yet

Date: 2026-12-08. **Superseded by `../explicit2/NOTES.md`, where methods with 30, 37, 41, 45, 49 stages at orders 15, 17, 18, 19, 20 were built from the candidates found here.** Status of this file: no tableau was built here. There are real double-precision solutions of derived polynomial equations that would give 30 stages at order 15 and 37, 41, 45, 50 at orders 17 to 20. Not checked by anyone else.

Labels: [P] proved here; [X] computed exactly; [N] numerical, double precision; [Q] quoted; [H] heuristic count; [C] conjecture or open.

Sources. D. K. Zhang, `dzhang314/RKResearch` (AI-generated, not checked here), read at commit d78e242d: `upper-bounds/README.md`, the notes on 42 stages at order 18 and 51 at order 20, and `research/erk12-f9-offmesh-interleaved-repeat-twelve/README.md`. The notes for orders 13 to 17 were not found, and the one for order 19 was not read. The endpoint correction is from M. Moenius, doi:10.5281/zenodo.24887326. BUILD = `../../nonlinear/build/NOTES.md`. Choosing nodes from the remaining moment equations: `cgpt/lower-bound-slack-constructions.md`.

## 1. Notation

P_j, J, good rows, Theorem E, `pi`, `psi`, I, v_s as in BUILD. A(j): functionals on P_j that belong to rows of order j. U(j): the polynomials in P_j killed by A(j); u_j = dim U(j). *Front K*: U(K) = 0. E_x, I_x: evaluation at x, integral over [0,x]. mu = I_1.
*Seed q*: a method of order q on [0,1] followed by the evaluation at 1. Then A(j) is spanned by E_0, E_1 (j <= q) and mu t^i (i <= q-1-j).
*Mark*: a stage of the first part with functional E_x. g: number of marks of order K+1, including the node 0.
First part: front K, so dense order n = K+1. Second part (reversed): front e, with a *chain*: I stages of order e+1 at nodes x_1..x_I with functionals psi p_i, p_i = product of (t-x_u) over u > i. I = K+2-g, and p = K+e+3.
w = u_e just before the chain. R0: number of stages of the second part before the chain. **Total: (first part) + I + R0.**

## 2. Zhang's methods in these terms [Q, my reading]

| | p = 20 | p = 18 |
|---|---|---|
| first part | 26 stages, K = 9, g = 5 | the same, plus one stage for one moment condition |
| seed | Stepanov's order 10 with 15 stages, and its endpoint | the same |
| next stages | 4 stages that raise dim A(8) to 7 and dim A(9) to 4, 3 signed functionals (order 9), 3 marks (order 10) | the same |
| reversed part | e = 8, 11-stage seed of order 8 for linear problems, 30 rows | e = 6, 7-stage seed of order 6, 20 rows |
| removed by merging with first-part marks | 5 | 5 |
| total | 26+30-5 = 51 | 27+20-5 = 42 |

All reversed nodes are nodes of one quadrature rule (13 and 10 nodes). A node that occurs several times is used through a weighted mean of its stages.

**What our construction wastes in comparison.** (i) The seeds: BUILD starts from dense predictors of low order; a method of order q with its moments mu t^i is a better start. Dense order 10 takes 26 stages with five marks, against 28 in BUILD. (ii) Marks inside the first part replace separate evaluations. (iii) A long chain (I >= w), while Lemma D of BUILD needs w >= 2I+1.

## 3. Counts

`dims.py` [H]: a stage of order H is possible if 2u_{H-1} < u_H (generic ranks). Two parts can be joined only if dim U(K+1) + dim V(e+1) <= e+2. This gives 19, 22, 25, 28, 32, 36, 40, 44, 48 for p = 12..20. It is too optimistic: it gives 14 and 16 at p = 10 and 11, where the minimum is 15 and 17. Reason: the joining for linear problems (DIRK notes, Theorem 3) is not enough for nonlinear ones (`t_join0.py` [X]: no solution for K = 4, e = 3 and e = 4).

First parts, after the restrictions of Section 4 [H]: K = 7: 18 stages, g = 4. K = 8: 22 stages, g = 5. K = 9: 26 stages, g = 5 (Zhang).
R0 [H]: e = 5: 8 (w = 3). e = 6: 11 (w = 3). e = 7: 14 (w = 4), 15 (w = 3). e = 8: 18 (w = 4), 19 (w = 3).

| p | Zhang | with w = 3 | better choice | K, e | state |
|---|---|---|---|---|---|
| 15 | 31 | 31 | **30** | 7, 5 | [N] 4 solutions of the equations; also needs Section 6 |
| 16 | 34 | 34 | 33 | 7, 6 | one equation more than unknowns; 600 starts, none found |
| 17 | 38 | 38 | 37 | 7, 7 | [N] 9 solutions, one with distinct nodes |
| 18 | 42 | 42 | 41 | 8, 7 | [N] 19 solutions, one with distinct nodes |
| 19 | 46 | 46 | **45** | 8, 8 | [N] 16 solutions, most not admissible (Section 5); two with distinct nodes, and one with a distance of 0.0003 |
| 20 | 51 | 51 | 50 | 9, 8 | [N] 10 solutions, three with distinct nodes; first part from Zhang's note, which states that generic marks are possible [Q] |

So Zhang's counts at orders 15 to 20 equal the count with w = 3.

## 4. First parts

S has order K-1 and node s1, T and H have order K and nodes s2, s3; then the marks. q spans U(K-2) of the seed.
- [P] *Double zeros.* If I_x and E_x are available at order K, then Ju has a double zero at x for u in U(K). Since Ju has degree <= K+1, this limits the marks made before the front is complete.
- [P] *Repeated nodes.* T vanishes on J^2 q, J(t-s1)q and (t-s2)Jq, and (t-s1)Jq = J(t-s1)q + J^2 q. So (s1-s2) T(Jq) = 0. A stage at the node of an earlier stage is allowed only if the row m' vanishes there; for s1 = s2 this means T((t-s1)q) = 0. Solutions that violate this are not methods. Many numerical solutions were of this kind.
- [X] `ffcount.py`, all points over F_61 with T = I_x2 - h1 I_x1 - h2 E_x1 and H = I_x1: none with s1 != s2; admissible points with s1 = s2: 0 (K = 6), 2 (K = 7), 4 (K = 8). One prime only.
- `fwd3.py` (exact resultants, numerical roots): for K = 7, x1 is a root of a polynomial of degree 4 with two real roots, x1 = 0.1104647658, x2 = 0.6183639901, s = 0.0474009575 and the reflection t -> 1-t. For K = 8 the degree is 18 and there are 8 real solutions, for example x1 = 0.4633556855, x2 = 0.6773078970, s = 0.5399534795, with third mark 0.26326. The third marks in `marks.py` have only five digits, so all results for K = 8 belong to slightly perturbed marks and must be refined.

These first parts have **not** been built as tableaux. For K = 7 the seed can be Cooper and Verner's 11-stage method: order 8, and stage errors O(h^5) at all stages with nonzero weight [N, 70 digits, all trees, `real.py`]. For K = 8 the seed would be Stepanov's method.

## 5. Second parts

- w = 3 (`red5.py`) [N]. Two branches: T = psi p_1 J, H = psi p_0, or T = psi p_0, H = psi p_1 J with s3 = x_1. One real solution each, for e = 6 and e = 5 with K = 7. The counts are Zhang's.
- w = 4 (`red7.py`, `red7b.py`) [N]. Stages S, T6, H6, T1, T2, T3 and the chain. The first version also found solutions with s3 = s4, where the row m' does not vanish at the earlier stage. These are not admissible. `red7b.py` removes them.
- *Solutions with {s1, s2} = {0, 1} are not admissible* (most solutions of `red7b.py`, branch 0). Let S, of order j = e-2, have the node x = 0 or 1. Take f in P_{j-1} with f(x) = 1 that is killed by the other functionals of A(j-1). Then (t-x)f is in U(j), which has dimension 3, and Jq, (t-x)q, (t-x)f are independent ([X], `t_node01.py`, e = 7, 8, 9). S vanishes on the first two and not on U(j), so S((t-x)f) != 0. This is the coefficient of E_x in the functional of m'. The available rows of order j-1 are E_0, E_1 and mu t^i, so m' does not vanish at the seed's stage at x, and the division by C-x is impossible. [P for seeds without null rows of order j-1 that involve this stage.] If only s2 is 0 or 1, the same solution with s1 and s2 exchanged has s1 in {0, 1}; the pairs found are always {0, 1}. **Any search should reject them.**
- Solutions whose nodes (0, 1, chain, s1..s5) are distinct, in `candidates/` (lines counted from 1; distance: least distance of two of these nodes):

| p | stages | file | line | residual | distance |
|---|---|---|---|---|---|
| 17 | 37 | `red7b_e7K7br0_51.jsonl` | 2 | 1e-14 | 0.017 |
| 18 | 41 | `red7b_e7K8br0_51.jsonl` | 13 | 1e-15 | 0.0055 |
| 19 | 45 | `red7b_e8K8br0_41.jsonl` | 9 | 1e-15 | 0.032 |
| 19 | 45 | `red7b_e8K8br1_41.jsonl` | 1 | 3e-14 | 0.002 |
| 20 | 50 | `red7b_e8K9br0_51.jsonl` | 2, 3, 10 | 5e-15, 3e-15, 2e-14 | 0.020, 0.002, 0.010 |

 The node s6, the other nodes of the seed, and the conditions z != 0 and (H3) were not checked. Branch 1 gave nothing for p = 17 (4000 starts) and p = 18 (9000 starts).

## 6. Order 15 with 30 stages

K = 7, e = 5, 18+4+8. Marks 0, m1, m2, m3 of order 8, and one mark w of order 7 only. With it the chain has 4 stages instead of 5. Two things are needed:
1. *[C] If e <= K-1, marks of order K suffice for the scaling z; the order K+1 is needed only in the orthogonality condition U(K+1) orthogonal to V(e+1).* Support: `t_join2.py 4 2` [X] gives a method of order 9 (19 stages, all trees modulo a prime) with only O(h^{K+1}) required at the second part. This is weak evidence: in that example U(K+1) = 0, so a random functional works as well as psi, and the orthogonality condition is not tested.
2. The evaluation at the reversed origin must be one of the functionals <pi_4 q .> on P_6. This fixes m1, m2, m3 up to one parameter.

`red3b.py` [N]: three real solutions in branch 0, one in branch 1 (`candidates/red3b_*.jsonl`, residuals 4e-15 to 2e-14). Example: d = 1.0969, w = 0.21311, marks 0.06767, 0.40722, 0.61551, chain x2, x3, x4 = 1.24421, 0.03111, 0.17746; x1 is free. The branch 1 solution has chain nodes 0.5 and 0.0 and may be degenerate.

## 7. What was not done

- **No tableau was built or tested at any of these orders.** The script for order 15 (high-precision refinement, both parts, joining, tree test) was refused by a permission check, before any file was written. Following the rules for this task it was not run in another form. The command also asked for up to 300 seconds on the laptop, which is over the limit; it belongs on the workstation.
- The candidates are double-precision zeros. The user does not want exact values or certificates for methods with more than 30 stages (instruction of 2026-12-08): about 60 digits and separate numerical tests from the file are enough, labeled numerical.
- The searches were short (at most about 9000 starts per run). The failure at p = 16 (600 starts) is evidence, not a proof.
- Orders 21 to 24 were only counted.

## 8. How to continue

The refused step needs the user's or supervisor's permission first. Run it on the workstation, not on the laptop.

**Second part, w = 4 (orders 17 to 20).** A line of `candidates/red7b_*.jsonl` has K, e, I, br, `mk` (marks x1, x2, x3 divided by a, without 0 and 1) and v = (a, d, x_1..x_I, s1..s5, h, zeta, c0, c1). Reversed time tau: t = 1 - d tau. psi(f) = integral over [0, 1/d] of pi(1 - d tau) f, pi with the zeros 0, a, a mk. Put P0 = psi p_0, P1 = psi(p_1 J .), P2 = psi(p_2 J .) + zeta psi p_1. **In `red7b.py` every functional is first divided by its norm in the Legendre basis of `rev2.py`; zeta, c0, c1 refer to this normalization.** Recompute them in the new basis before refining.
1. Refine: fix three of the unknowns in branch 0 (x_1 is free there), two in branch 1, and use Newton's method on the equations of `res` in `red7b.py`. For K = 8 first recompute the marks from `fwd3.py` with all digits.
2. Seed of order 6 (e = 7) or 8 (e = 8) for linear problems, with all weights nonzero if possible. Then the stages
 S: order e-2, node s1, functional zero on Jq and (t-s1)q;
 T6: order e-1, node s2, zero on Jq, J^2 q, J(t-s1)q, (t-s2)(t-s1)q;
 H6: order e-1, node s3, zero on J^2 q, (t-s3)Jq, (t-s2)(t-s1)q + h Jq;
 T1 = P2 + c0 P1 + c1 P0 (node s4), T2 (s5), T3 (s6): order e. Branch 0: T2 = P1, T3 = P0, s6 from T3((t-s6)u) = 0, u the last element of U(e-1). Branch 1: T2 = P0, T3 = P1, s6 = x_1;
 chain: psi p_i, order e+1, node x_i, with m' = minus the row of the previous stage (first: the row for P0).
 `Sys.stage` in `real.py` adds a stage with given node, order and functional, and stops if m' does not vanish at an equal node. `Sys` has not been used yet.
3. Every stage needs a nonzero entry in the row of psi, or its node 1 - d c must be a mark ((H3) in BUILD).

**First part, K = 7 or 8 with isolated marks.** Seed of order 8 or 10. S: order K-1, node s, zero on Jq and (t-s)q. T = I_x2 - h1 I_x1 - h2 E_x1: order K, the same node s, zero on (t-s)q; h1, h2 from T = 0 on J^2 q and (t-s)Jq. H = I_x1: order K, node x1. Then the marks x1, x2 (and x3 for K = 8) of order K+1. For K = 7 one more stage of order 7 or 8 completes the front. The stages in the support of m' need 2v >= (order)+1. Scale by a.

**Joining.** Theorem E of BUILD applies if all marks have order K+1 (orders 17 to 20). Otherwise solve the linear system of `joinnl.py` over the reals: unknown z, beta, b1; it is linear because at most one child of a vertex is inexact.

**Order 15.** A line of `candidates/red3b_br0_1.jsonl` has v = (d, w, alpha, m1, m2, m3, x1..x4), physical marks, alpha for orthonormal L_8. Second part: seed of order 4; S of order 4 at a free node s1; T = psi(p_1 J .), order 5, s2 from T((t-s2)(t-s1)q) = 0; H = psi p_0, order 5, s3 from H((t-s3)Jq) = 0; x1 free; chain of 4. First part: seed of order 8, a = one of the m_i, X1, X2, W = the other marks divided by a; S of order 6 at a free node; T = I_X2 - b1 E_X1 - b2 I_X1 - b3 E_W (order 7) zero on Jq, J^2 q, Jtq, s2 from T((t-s2)(t-s1)q) = 0; H = I_X1 - c E_W (order 7) zero on J^2 q, s3 from H((t-s3)Jq) = 0; then E_W (order 7), E_X1, E_X2 (order 8).

**Order of work.** (1) Order 17: the smallest case that needs no conjecture; its first part uses Cooper and Verner's method. (2) Orders 18, 19, 20 in the same way. For order 20 the first part is Zhang's, with 26 stages. (3) Order 15: decides item 1 of Section 6; with 30 stages, a certificate may still be wanted. (4) Order 16, and w = 4 together with a mark of order K, which would give 49 at order 20 [H].

## 9. Files

`dims.py` counts. `modp.py`, `joinnl.py` linear algebra, spans of all forests and the joining modulo a prime. `t_join0.py 4 3`, `t_join1.py 4 3`, `t_join2.py 4 2` tests. `ffcount.py 61 K`, `fwd3.py K` first parts. `red5.py e K A|B starts seed`, `red7b.py e K branch starts seed`, `red3b.py branch starts seed` second parts. `t_node01.py` nodes 0 and 1. `marks.py` data. `real.py` high precision. `candidates/` solutions and logs. `methods/` is empty.
Earlier versions, not needed: `polysolve.py` (imported by `fwd.py` and `rev.py`), `fwd.py`, `fwd2.py`, `rev.py`, `rev2.py` (imported by the `red*.py` scripts), `red3.py` (order 16), `red7.py` (imported by `red3b.py`). `tmp/` is scratch.
