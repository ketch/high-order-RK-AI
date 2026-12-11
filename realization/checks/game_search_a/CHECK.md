# Check A (line by line) of `realization/game_search/` (machine search on the one-end game)

Date: 2026-12-11. Independent checker A (one AI agent). Not peer reviewed.
Labels: [P] proved (short argument, checked here by hand), [X] exact computation over Q or a number field,
[M] exact computation modulo the prime P = 2147483579, [N] numerical, [H] hypothesis, [Q] quoted.

Object of the check: `../../game_search/NOTES.md` (236 lines, as of 05:28 on 2026-12-11) and its scripts and results.
The files in the repository (`*.py`, `res/*.json`) are byte-identical to those in `~/rk_gamesearch/` on the workstation (md5).
All computations below ran on the workstation in `~/rk_chk_game_a/` (cores 0 and 2, one single-threaded process per core,
MemoryMax = 8G, python-flint 0.9.0, sympy 1.12); their logs are copied to `logs/`: `core0.log` (cubics, negative controls,
lem:opening, mod-P checks; its first `env.verify` and exact parts failed on two bugs of mine, fixed and rerun),
`core0b_first.log` (`env.verify` rerun), `core0b.log` (exact checks), `core0c.log` (determinism, `test_opening.py`),
`core2.log` (replays and searches rerun), `pids.txt`.

## Verdict

**Holds with corrections.** The legality proof of the chain move is correct, the environment implements Lemma A and
the definition of admissibility correctly, and every stored system on which a stage count rests passes an independent
check from (A, C, eta) alone. All the stage counts asked about are confirmed: 8, 11, 14, 17, 21, 25, 29, 34, 39 at
k = 4..12 and 50, 61, 73, 87 at k = 14, 16, 18, 20 [M]; the lifts at k = 4..11 over Q and at k = 7, 8 over the two
cubic fields [X]; both cubics are irreducible with three real roots. The S_lin bounds are correct arithmetic, but they
are [M] statements that still need (i) systems in characteristic 0 with real nodes, (ii) eta_s != 0 (or Theorem 2 for
general z), and (iii) z_s != 0 in the joined tableau for ordinary tableaux (Section 5). The corrections (Section 7) are
in statements, not in the counts: a wrong per-order list at k = 20, an "iff" in Section 7 that is only "if", a claim
about the k = 9, 10 replays that the code does not establish, the status of the quoted bounds d_k >= 3, 5, 7, 9, 11
(proved for methods, not written for admissible systems), and the fact that the current code does not reproduce the
stored results at k = 8 and 10.

## 1. Legality of chain(y, m, H) (NOTES Section 1) [P]: correct

Setting (NOTES Section 0, `../../growth_measure/NOTES.md` Section 1). A stage s has a stored row r_s (r_s[s] = 1, support
in stages <= s) of stored order h_s with functional nu_s on P_(h_s). The stored model uses M_j = span{nu_s|P_j : h_s >= j}
and M_j^(y) = {functionals of combinations beta of rows with h_s >= j such that the combination vanishes at every stage with
node y}. Lemma A: a new stage (y, H, nu) exists iff nu o J in M_(H-1) and nu o (t - y) in M_(H-1)^(y).

The chain has stages i = 1..m, node y, order H_i = H + i - 1, functional nu_i = psi o J^(m-i) restricted to P_(H_i)
(J^(m-i) maps P_(H_i) into P_(H+m-1), the domain of psi). They are added in the order i = 1, ..., m, so stage i sees the
old rows plus the chain stages 1..i-1.

- *Integration predecessor.* nu_i o J = psi o J^(m-i+1) = nu_(i-1) on P_(H_i - 1) = P_(H+i-2), the domain of nu_(i-1).
  For i >= 2, stage i-1 has stored order exactly H + i - 2 (only the last chain stage is extended, `env.py` line 264),
  so nu_i o J is in the current M_(H_i - 1). For i = 1 nothing new is available, and the condition is
  psi o J^m in M_(H-1)(old), i.e. psi annihilates J^m U_(H-1). Correct.
- *Multiplication predecessor.* nu_i o (t - y) must lie in M^(y)_(H+i-2)(current). Among the chain stages 1..i-1 only
  stage i-1 has stored order >= H + i - 2. Its row has entry 1 at stage i-1, which has node y, and every old row is 0 there
  (support in earlier stages). So a combination that vanishes at all y-stages has coefficient 0 on that row, and
  M^(y)_(H+i-2)(current) = M^(y)_(H+i-2)(old). The condition is that psi annihilates J^(m-i)(t - y) U^(y)_(H+i-2). Correct.
  (The NOTES' phrase "0 at the other chain stages" is true, because the construction puts r_i = 0 at stages with node y,
  but it is not needed; what is needed is the entry 1 at its own stage and 0 for the old rows.)
- So the chain is legal iff psi annihilates X_m(y). The "iff" is with respect to the stored model (stored orders can be
  lower than the true orders). That is the right direction for correctness: every stage it accepts is a genuine stage
  (the predecessor rows used are genuine rows of the stated orders), and each stage is checked again by Lemma A in
  `add_stage` and the result by `verify`. m = 1 is Lemma A itself.
- *Fresh y.* For a node not used before U^(y) = U, so X_m(y) = X0 + y D1 is affine in y, as used in `special_nodes`
  (`chain_rows(..., fresh=True)`). Correct.
- *m = 2 is lem:opening* (`writeup/proof/short_proofs.tex`, lines 630-678). With psi = ev_xi on P_(H+1), H = 3: stage 4 has
  order 3 and functional psi o J = (p -> int_0^xi p), stage 5 has order 4 and functional ev_xi, and both have node xi. This is
  the lemma's c_4 = c_5 = xi, u_3 = int_0^xi, u_4 = ev_xi, and u_4 C = xi u_4 is sigma = 0 for stage 5. Checked in the found
  systems from (A, C, eta) alone (`chk_opening.py`, s4, s5, s6, r4, r5, r6): dim F_1..F_4 = 0, 1, 2, 3; c_4 = c_5 = xi is the
  logged special node of chain(y, 2, 3) at stages 4, 5; the rows on stages 2..4 and 2..5 orthogonal to F_3 and F_4 are unique up
  to a factor; u_4 C = xi u_4; u_4 C^i eta = lam xi^i (i = 1..4); u_3 C^i eta = lam' xi^(i+1)/(i+1) (i = 1..3). [M]
  (Over Q the opening node is 18/5 or -2/23 in the replays.)

## 2. The environment [P for the reading, M for the reruns]: right model

- `State.__init__`: stage 1 has node 0, row e_1, functional ev_0, order k, A = 0, eta_1 = 1. e_1 w eta = ev_0(w^) for every
  word (c_1 = 0, first row of A zero, and w^(0) = 0 for |w| >= 1), so the order is unbounded. Correct.
- `_predecessors`/`add_stage` implement Lemma A (ii)/(iii): tg and ta are the moments of nu o (t - y) and nu o J on P_(H-1);
  the sigma system includes the vanishing at the y-stages (rows of R at Sy); r_i = sigma_i/(c_i - y) for c_i != y, 0 for
  c_i = y, r_n = 1; the new row of A is alpha - sum r_i A_i, eta_n = nu(1) - sum r_i eta_i. This gives r A = alpha,
  r(C - y) = sigma, r eta = nu(1), from which r w eta = nu(w^) for |w| <= H follows by induction on w. Correct.
- `_extend` (greedy extension of the last stage): nu' on P_(h+1) with nu'|P_h - nu in M_h and the Lemma A conditions at h+1.
  Correct; the stage is checked again by `_predecessors`.
- `verify` uses only S.A, S.c, S.eta: V_0 = <(eta, 1)>, V_(i+1) = span(V_i, (A,J) V_i, (C,t) V_i), k steps, so V_k is the span of
  (w eta, w^) for |w| <= k; dim E_k = rank of the columns; admissible iff rank V_k = rank of the columns. The truncation
  `pol[:L-1]` in J and t never drops a nonzero coefficient (degree <= i-1 at step i <= k). It does not check that A is
  strictly lower triangular (true by construction; checked below). Minor: `verify` needs the module tables INV, FACT, which
  are set only by `State()`, so calling it on a system loaded from json needs `env._tables(k)` first (`rerun_verify.py`).
- Rerun of `env.verify` on all 34 stored mod-P systems (`rerun_verify.py`): all return (n, True, True), equal to the stored
  values.

## 3. The stage counts N(k) [M]: confirmed

Own verifier `chk_modp.py` (python-flint `nmod_mat`, none of the numba code): P is prime; A is n x n strictly lower
triangular; c_1 = 0; A eta = C eta; dim E_j and admissibility at every j <= k by the closure above; d_j = dim F_j =
dim E_j - (j + 1) compared with the stored d (stored stage orders); for k <= 12 also by explicit enumeration of all
2^(k+1) - 1 words (no closure). Negative controls (`negctl.py`): changing one entry of A (three cases) or merging two nodes
in the 17-stage k = 7 system, and changing one entry of A in the k = 7 system over K, are all rejected.

| k | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 | 14 | 16 | 18 | 20 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| file | s4_B20 | s5_B20 | s6_B20 | s7_B20 | s8_B20 | s9_B20 | s10_B20 | w11_B60 | w12_B60 | mac14 | mac16 | mac18 | mac20 |
| n = dim E_k, admissible at k [M] | 8 | 11 | 14 | 17 | 21 | 25 | 29 | 34 | 39 | 50 | 61 | 73 | 87 |
| all words checked | yes | yes | yes | yes | yes | yes | yes | yes | yes | | | | |
| eta_s = 0 (mod P) | 0 | **1** | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |

All d-sequences from the closure equal the stored ones (also for the other 21 stored systems: r4-r12, s11, s12, s14-s24,
w13, w14, mac12, seed12, seed20, which also all pass). The formula N(k) = k + 1 + sum_(j<k) ceil(j/3) gives 8, 11, 14, 17,
21, 25, 29, 34, 39, 44, 50 at k = 4..14 (recomputed). N1(k) of the pipeline: 7, 12, 18, 25, 29, 33, 37, 46, 51, 61, 77, 89,
101, 134 at k = 3, 4, 6, 7, 8, 9, 10, 11, 12, 14, 16, 18, 20, 24 (recomputed; agrees with the NOTES).
The move counts quoted for k = 20 (12 layers of lengths 2-5 starting at orders 7-18, 2 special m = 2 chains, 14 special,
14 repeated-node and 15 fresh single stages) agree with the log of `mac20.json`.

**Reproducibility.** Rerunning the searches with the code now in the folder (same arguments and seeds, `core2.log`):

| run | k = 4 | 5 | 6 | 7 | 8 | 9 | 10 | w11 (B = 60) | w12 (B = 60) | mac14 | mac16 | mac18 | mac20 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| stored | 8 | 11 | 14 | 17 | 21 | 25 | 29 | 34 | 39 | 50 | 61 | 73 | 87 |
| rerun, current code | 8 | 11 | 14 | 17 | **22** | 25 | **30** | 34 | 39 | 50 | 61 | 73 | 87 |
| rerun identical to stored (nodes, A, eta, functionals, log) | no | no | no | no | no | no | no | yes | yes | yes | yes | yes | yes |

The current code is deterministic (two runs at k = 8 are identical, `core0c.log`). The stored s4-s10 (B = 20, seed 1)
results were written at 04:44-04:48, before the last changes of `env.py` (04:56:35) and `search.py` (04:58:00) (file times
on the workstation), so they come from an earlier version of the code, which is not kept. This does not affect the
counts 21 and 29, because the stored systems themselves pass the independent check; but the NOTES' table row "this
search, all special nodes" cannot be regenerated at k = 8, 10 with the code in the folder (the wide-beam and macro results,
on which 34, 39, 50, 61, 73, 87 rest, are reproduced exactly; mac20 took 774 s). The json files should record the code
version and the environment (GS_MACRO is not in `args`).

## 4. The exact lifts [X]: confirmed

Own exact verifier `chk_exact.py`: an element a of K = Q[x]/(g) is replaced by the 3 x 3 rational matrix of multiplication
by a, so K^n becomes Q^(3n); the Q-closure of {x^i (eta, 1)} under (A, J) and (C, t) is the K-closure, and dim_K = dim_Q/3.
This uses neither `nf.py` nor `env_q.py`. Results (exact over Q, python-flint `fmpq_mat`):

| file | field | k | n = dim E_k | admissible at k | A eta = C eta | eta_s = 0 | time |
|---|---|---|---|---|---|---|---|
| q4, q5, q6 (from s4-s6) | Q | 4, 5, 6 | 8, 11, 14 | yes | yes | 0, **1**, 0 | < 1 s |
| qnf7 (from s7) | K_7 (cubic) | 7 | 17 | yes | yes | 0 | 8 s |
| qnf8 (from s8) | K_8 (cubic) | 8 | 21 | yes | yes | 0 | 21 s |
| qr4, qr5, qr6 (rational mode) | Q | 4, 5, 6 | 8, 11, 14 | yes | yes | 0, 0, 1 | < 1 s |
| qr7, qr8, qr9 | Q | 7, 8, 9 | 18, 22, 26 | yes | yes | 3, 1, 0 | 13 s for qr9 |
| qr10, qr11 | Q | 10, 11 | 31, 36 | yes | yes | 0, 1 | 223 s, 53 s |

All A are strictly lower triangular and c_1 = 0. So N(4) <= 8, N(5) <= 11, N(6) <= 14 over Q; N(7) <= 17 and N(8) <= 21
over the reals (one cubic irrationality each); 18, 22, 26, 31, 36 over Q at k = 7..11 [X].

Cubic fields (`chk_cubic.py`, sympy): both polynomials are the ones in the NOTES and in the json files, have content 1, are
irreducible over Q, and have positive discriminant, hence three distinct real roots:
- k = 7: g = 256483885003 x^3 + 33271160180 x^2 - 382165844 x - 55246464, disc = 6.18e39 > 0, roots -0.128242, -0.041729,
  0.040251;
- k = 8: g = 83189987195 x^3 + 10823601004 x^2 - 117365068 x - 17762256, disc = 6.71e37 > 0, roots -0.128110, -0.041835,
  0.039838.
In both systems x is the node of two stages (the chain(y, 2, 6)), and one later node is a non-rational element of K. A field
embedding K -> R preserves all ranks, so each real root gives a real system with 17 (21) stages, admissible at 7 (8). [P]

Replays rerun with the authors' `replay_q.py` from the stored move sequences (same seeds, `run_core2.sh`): all 13
outputs (q4-q6, qnf7, qnf8, qr4-qr11) are identical to the stored files in k, stages, c, eta, A, orders and verify, with
the same special nodes (18/5 or -2/23 for the opening, 558/583, and the same cubic extensions at the move chain(y, 2, 6)).
`test_opening.py` also reproduces: one special node for chain(y, 2, 3) after two generic stages, 8 stages at k = 4, and
no chain(y, 2, 3) with a fresh random node.

## 5. Corollary 3 and the S_lin bounds

Source: `../../quadratic/construct/NOTES.md`, Theorem 2 and Corollary 3 (checked there and in
`../quadratic_construct/CHECK.md`; I did not recheck the proof of Theorem 2, only how it is applied).
Arithmetic of S_lin(e + e' + 2) <= N(e) + N(e'): S_lin(20) <= 2 N(9) = 50, S_lin(24) <= 2 N(11) = 68, S_lin(34) <= 2 N(16)
= 122 (132 with the plain beam's 66), S_lin(36) <= N(16) + N(18) = 134, S_lin(38) <= 2 N(18) = 146, S_lin(40) <= N(18) + N(20)
= 160, S_lin(42) <= 2 N(20) = 174. All correct. 160 < 184 at order 40 (the joined pipelines, FINDINGS 53 and
`stage_bounds.md` line 60).

What is still missing before these are bounds for real methods:
1. **Characteristic 0, real nodes.** N(16) <= 61, N(18) <= 73, N(20) <= 87 (and N(9) <= 25, N(11) <= 34) are [M] only.
   `replay_q.py` does not support layer moves, and the special nodes may need towers of number fields. A system over a
   number field is not enough: Theorem 2 then gives a method over that field, and a real method needs a real embedding
   of the whole tower (for the cubics above all roots are real, but nothing is known for the later systems).
2. **z = 1 in Theorem 2.** Theorem 2 is stated for (A1, C1, 1) and (At, Ct, 1). The game's systems have a general eta. If all
   eta_s != 0, D = diag(eta) gives the similar system (D^-1 A D, C, 1), with the same dim E_k, still admissible, and A1 1 =
   C1 1 because A eta = C eta. For the mod-P systems used, all eta_s are nonzero mod P (table of Section 3), but this must be
   checked again for the lifted systems (new random choices). Otherwise one needs Theorem 2 for general z; its proof seems to
   go through (part (a) only uses phi(w z1) = w^ and A1 z1 = C1 z1), but this is not written. Note that the k = 5 system
   (11 stages, also its Q-lift q5.json) has an eta_s = 0, as do qr6, qr7, qr8.
3. **z_s != 0 in the joined tableau** for ordinary tableaux (c = A 1), which is what the 184 of FINDINGS 53 counts: either all
   z_s = (W 1)_s != 0, or the repair of construct/NOTES Section 4 (no extra stage if an earlier stage has the same node and
   z_q != 0, otherwise one Euler stage per such s). Not checked by the game-search agent (the NOTES say so). For systems
   (A, C, z, b) with A z = C z this is not needed.
4. Corollary 3 counts dim E_k; here dim E_k = n for every system used (checked), so nothing is lost.
Disjoint nodes of the two parts (scaling h1, h2) are no restriction over R.

Two statements of NOTES Section 6 to correct: "all modulo P except k <= 7" should be "except k <= 8" (21 stages at k = 8 are
lifted to a cubic field), and the values S_lin(20) <= 50 and S_lin(24) <= 68 are [M] as well.

## 6. Quoted bounds and their sources

| statement in NOTES | source | status |
|---|---|---|
| d_k >= 3, 5, 7 at k = 4, 5, 6 ("proved lower bound", table of Section 2) | `../../one_more/LEADS.md` line 6 ("d_k >= 0,0,1,2,3,5,7,9,11 for k = 0..8"), from `writeup/proof/short_proofs.tex` (lem:growth, thm:count) and `../../growth/PROOF.md` (two per degree) | proved for (minimal generalized) tableaux of order p with 2k <= p, not for every admissible system; see below |
| d_7 >= 9, d_8 >= 11 (Section 3, lower-bound row 17, 20) | the same line of `one_more/LEADS.md`, quoted via `../../relaxed_games/NOTES.md` line 37 | the same caveat; the NOTES state it for d_7 (line 94) but the table row does not |
| generic beam 9, 12, 15, 19, 23, 28, 33, 37, 42, 54, 67, 84, 98, 136 | `../../growth_measure/NOTES.md`, Status table | agrees |
| pipeline with known starting systems 20, 26, 31, 36, 47; best sequences 99 at k = 20, 137 at k = 25, 169 at k = 29 | `../../quadratic/construct/NOTES.md`, table "dim E_k of the best systems" | agrees |
| N1(k) formula values | construct/NOTES Theorem 1 | recomputed, agree |
| joined pipelines 61, 82, 184 (orders 20, 24, 40) | construct/NOTES table; FINDINGS 53; `stage_bounds.md` line 60 | agree |
| full methods 47, 65, 118 at orders 20, 24, 32 | `README.md` table (118 is marked \*) | agree |

On the status of d_k >= 3, 5, 7, 9, 11 for the one-end problem: the bound d_j >= j - 1 (so d_4 >= 3) does hold for every
system admissible at k >= j [P]: the proof of lem:growth goes through with admissibility in place of the weights b. If
F_j = F_(j+1) = U for some 1 <= j <= k - 1, then U is A- and C-invariant and contains 2AC eta - C^2 eta (polynomial zero,
in F_2), so z = C eta satisfies z - 2 C^+ A z in U, and nilpotency of C^+ A gives z in U, a column of E_(j+1) with polynomial
zero and also with polynomial t, which admissibility at j + 1 excludes. With the 8-stage system over Q (q4.json) this gives
**N(4) = 8** [P, X]. For d_5 >= 5, d_6 >= 7, d_7 >= 9, d_8 >= 11 the proofs in the record (`growth/PROOF.md`, lem:opening)
assume a generalized tableau of order p with the fewest stages; I found no written proof for arbitrary admissible
systems. One possible route: join the system with itself by Theorem 2 (order 2k + 2, F_k unchanged by part (a) of its
proof) and reduce to a minimal tableau; this needs characteristic 0, z = 1 and a reduction argument. Until then
N(5) = 11, N(6) = 14 and N(7) = 17 are conditional, as the NOTES say for k = 7.

## 7. Corrections to NOTES.md

1. Section 5: the numbers of stages of order j = 1..19 at k = 20 are **1,1,1,2,2,3,3,3,3,4,4,4,4,5,5,5,5,5,6** (from the
   stored orders and from the d-sequence, which the NOTES quote correctly), not 1,1,1,2,2,2,3,3,3,3,4,4,4,4,5,5,5,5,5 (that
   list sums to 62, not d_20 = 66). So the value m is held for 3, 2, 4, 4, 5 orders (m = 1..5), not "about m+2"; the [H]
   remark after it should be revised.
2. Section 7, macro moves: "[P] Legal iff psi annihilates ..." is only "if" for the layer and for the distinct-node J-chain.
   For distinct nodes the row of stage i-1 (order H+i-2, node y_(i-1) != y_i) can serve as an additional integration
   predecessor (layer) or multiplication predecessor (J-chain), so the exact condition is weaker and not linear in psi. The
   code uses the sufficient condition and checks every stage by Lemma A, so nothing computed is affected.
3. Section 3, k = 9, 10 replays: "stop at a later special move chain(y, 1, 9) whose locus has no root in the cubic field" is
   not established. `special_nodes_nf` returns no node whenever the gcd over K has degree != 1; it does not factor over K. The
   log line "gcd polynomial None" is printed because the copied state has no attribute `last_special_poly`. So "need a tower
   of two extensions" is [H].
4. Section 3, rational mode: "degree 1 modulo P, so that the node is rational over Q" is a heuristic filter (the locus mod P
   need not be the reduction of the locus over Q); the Q replays are what establish rationality, and they succeeded.
5. Labels: the NOTES define [Q] as "quoted" but write "[Q-verified]" and "[Q(xi)-verified]" for exact results over Q and K.
   Use [X].
6. The lower-bound rows of the tables (d_k >= 3, 5, 7 and d_k >= 9, 11) should carry the caveat of Section 6 here.
7. Section 2: "k = 5, 6 also use repeated nodes for later stages" — the stored k = 4 system also does (stage 7 repeats the node
   of stages 2, 3).
8. Section 7, policy search: "pipeline N1 77, 101, 137 at k = 25" mixes N1 (77, 101 at k = 16, 20; N1(25) = 141) with the best
   sequences (137 at k = 25). Section 6: the list "joined pipelines: 61, 82, -, -, 184" does not say which orders it refers to
   (it is orders 20, 24, 40 of the construct table).
9. Reproducibility (Section 3 above): the stored results at k = 8 and 10 are not reproduced by the current code.

## 8. Files (this folder)

- `chk_modp.py`: independent check of the mod-P systems (closure and explicit words, python-flint).
- `chk_exact.py`: exact check over Q and over K = Q[x]/(g) by the regular representation.
- `chk_cubic.py`: irreducibility, discriminant and real roots of the two cubics.
- `chk_opening.py`: lem:opening in the k = 4, 5, 6 systems from (A, C, eta).
- `rerun_verify.py`: the authors' `env.verify` on the stored systems. `negctl.py`: negative controls.
- `run_core0.sh`, `run_core0b.sh`, `run_core0c.sh`, `run_core2.sh`: the runs (workstation, `~/rk_chk_game_a/`); `logs/`: their output.
