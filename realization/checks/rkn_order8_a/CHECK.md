# Check A of `realization/rkn/order8/NOTES.md`, Section 2 (reduction of a 7-stage RKN method of order 8 to 41 systems)

Checker A, 2026-12-11. Independent of checker B (no coordination). I did not edit `realization/rkn/order8/`.

**Labels.** [P] proved by hand (re-derived here); [X] exact computation over Q; [M] modulo a prime; [N] numerical
(60-digit or 20-digit stored methods); [H] hypothesis. Notation as in `realization/rkn/NOTES.md` Sections 0 and 3.1 and
in the order-8 note: A = abar, C = diag(c), d = weights of y', b = weights of y, bhat = b - d(I-C); words in A (degree 2)
and C (degree 1); E_l, F_l, d_l = dim F_l (columns), Ehat_k, Fhat_k, dh_k = dim Fhat_k (rows); v := nu_0 1 = A1 - c^2/2,
u := nu_1 1 = Ac - c^3/6, rho_j = d C^j A - d p_j(C). START: c_1 = 0; END: c_n = 1 and b_n = 0. p = 8, n = 7.

## Verdict: **holds**

Every statement of Section 2 that I was asked to check is correct as written: Lemma 6', Lemma 7, the structure
equations (FF, START/TF, ROWS, END/ROWSE), the inequations, the 41 systems with the exclusion of SE_12, the merging
argument for c_1 = c_2 = 0, and the extra case splits of branch N (rank cases C4a/b x R4a/b, class of c_1). The union of
the 41 systems, with the splits as actually run, covers every 7-stage method of order 8 (indeed every 7-stage method
satisfying the conditions of linear problems y'' = M(t) y of order 8) over C, hence over R. The reduction uses only
linear algebra over a field of characteristic 0, and none of the Lemma 3 steps used at p = 8 needs the orthogonal-polynomial
(root location) argument, so nothing depends on reality.

No corrections to Section 2. Two remarks, neither a correction:
1. (record, Section 3, not Section 2) The 65521 evidence for one case of the N split, `sN47k2bb` (N_47, case bb,
   c_1 = c_2), was only a truncated summary line (no flags, no problem size); the output file on the workstation had
   been overwritten by a later run of the same input that was stopped after 57 s (empty `.out`, log "terminated by
   signal 15"). I reran the same input file (same flags per its `.gen` record): **[1] modulo 65521 [M]**, 91 s, peak
   1.44 GB (matching the summary line's 96 s, 1.44 GB). Files in `ws/`. The modulo-1073741789 run of this case was
   intact ([1]). So both primes now have a complete record for all 41 systems.
2. (alternative proof, optional) In Lemma 6' the last step can also use Lemma 3(a) instead of 3(d): under START,
   dim E_4 = 5 + d_4 = 6 (unique polynomials since 2*4 <= p), and the cut (I) at l = 4, k = 3 gives 7 >= 6 + dh_3 >= 8.
   Without both 3(a) and 3(d) the conclusion fails (ablation below), so one of them is needed.

## 1. Lemma 6' (bhat = 0) [P]

Re-derived line by line.
- Fhat_1 = span{bhat} (Fhat_1 has no rho_j term since j + 2 >= 2 > 1), so bhat != 0 gives dh_1 = 1.
- Lemma 1 (rows, j = 1; the row half uses z = d(I-C) and zA - z(I-C)^2/6 = rho_0 - rho_1 in Fhat_3, independent of
  bhat; I checked p_0 - p_1 = (1-t)^3/6): Fhat_1 is a proper subspace of Fhat_3, so dh_3 >= 2.
- Cut (II) at (l, k) = (4, 3) (k + l = 7 = p - 1); 2k = 6 <= p - 1, so dim Ehat_3 = 4 + dh_3 >= 6 (uniqueness holds with
  bhat != 0: b u = d(I-C)u + bhat u and bhat u lies in Fhat_k). Hence d_4 <= 1.
- Lemma 1 (columns, j = 2): d_4 >= d_2 + 1, so d_2 = 0, d_4 = 1; Lemma 2 (contrapositive) gives START.
- Lemma 3(d) with k = 3 (2k = 6 <= p - 2): e_1^T is orthogonal to F_4 and not in Ehat_3 (m = p-1-k = 4, m - 1 = 3 >= k,
  so the direct case of the proof applies). So 7 >= d_4 + dim Ehat_3 + 1 >= 8. Contradiction.
- Then b_7 = d_7(1 - c_7), END <=> c_7 = 1, and d_7 != 0 (else stage 7 is used by nothing and can be deleted, giving a
  6-stage method of order 8 against Theorem 2). Correct.

[X] `enum_dims.py` (my own enumerator of dimension vectors allowed by Lemmas 1-3 and all cuts, written from the lemma
statements, not from `equality_cases.py`; it lets dh_1 be 0 or 1 and dh_2 up to 3 when dh_1 = 1) finds **no** vector with
dh_1 = 1 in any of the four branches at (8, 7) (`enum_dims.log`). Ablation (`ablation.py`, `ablation.log`): dh_1 = 1
stays excluded with Lemma 3(c) or 3(d) or both switched off (Lemma 3(a) then does the job, remark 2), but with Lemma 3(a),
(b), (c), (d) all switched off, vectors with dh_1 = 1 appear in both START branches (204 in each). So the START-branch step really
needs a START refinement; the non-START branches need only Lemmas 1, 2 and the cut. Sanity: the enumerator gives no
vector at (8, 6), (7, 5), (6, 4) (Theorem 2) and many at (8, 8).

## 2. Lemma 7 (forced dimensions) [P, X]

Re-derived with the two cuts (I) (l, k) = (3, 4) and (II) (l, k) = (4, 3), both with uniqueness (2*3 <= 7), the +1 of
Lemma 3(c) (2l = 6 <= p - 2) and 3(d) (2k = 6 <= p - 2), Lemma 1 (d_3 >= 1, d_4 >= d_2 + 1, dh_3 >= 1, dh_4 >= dh_2 + 1)
and Lemma 2. I get exactly the stated values:
- N: d_2 = d_3 = 1, d_4 = 2; dh_2 = dh_3 = 1, dh_4 = 2.
- S: d_2 = 0, d_3 = d_4 = 1; dh_2 = dh_3 = 1, dh_4 = 2; and d_5 = 2 by (II) at (5, 2) with Lemma 3(d) (2k = 4 <= 6):
  d_5 <= 7 - 3 - dh_2 - 1 = 2, d_5 >= d_3 + 1.
- E: d_2 = d_3 = 1, d_4 = 2; dh_2 = 0, dh_3 = dh_4 = 1; dh_5 = 2 by (I) at (2, 5) with Lemma 3(c) (2l = 4 <= 6).
- SE: d_2 = 0, d_3 = d_4 = 1; dh_2 = 0, dh_3 = dh_4 = 1.
[X] `enum_dims.py 8 7` agrees index by index (d_0..d_7, dh_0..dh_7) with `../../rkn/equality_cases.py 8 7 7` and with the
values above (N: 0 0 1 1 2 {2,3} ...; S: d = 0 0 0 1 1 2 ..., dh = 0 0 1 1 2 ...; E mirror; SE: 0 0 0 1 1 for both).
It also reproduces `../../rkn/NOTES.md` 3.7 for (7,6), (6,5), (9,8) (branches impossible there: SE at (7,6); S, E at
(6,5); N at (5,4) and (9,8)).

## 3. Structure equations, inequations, the 41 systems, and the splits [P]

- FF (N, E): F_3 = span{v, Cv, u} = F_2 = span{v}; v_1 = -c_1^2/2 != 0 (not START), u_1 = -c_1^3/6, (Cv)_1 = c_1 v_1, so
  Cv = c_1 v and u = (c_1/3) v. Correct.
- START/TF (S, SE): d_2 = 0 is v = 0, i.e. A1 = c^2/2. F_4 = span{u, Cu, nu_2 1} (all u' nu_0 1 vanish) = F_3 = span{u},
  u != 0. **Merging argument** checked: if c_1 = c_2 = 0 then abar_21 = c_2^2/2 = 0, so Y_2 = Y_1 at the same time
  t_0, f_2 = f_1 for every f, and the stages merge (weights d_1 + d_2, b_1 + b_2, column abar_k1 + abar_k2) into a 6-stage
  method with the same y_1, y'_1, impossible by Theorem 2 (which holds for linear problems over any field of
  characteristic 0). So c_2 != 0; u_2 = abar_21 c_1 - c_2^3/6 = -c_2^3/6 != 0, (nu_2 1)_2 = -c_2^4/12, giving
  Cu = c_2 u, nu_2 1 = (c_2/2) u. Correct. [X] test: splitting stage 1 of Hairer's exact 8-stage method into two
  identical stages (`tests_methods.py`, negative control 3) gives a 9-stage method of order 8 (0 violated linear
  conditions) with c_1 = c_2 = 0, A1 = c^2/2 and (nu_1 1)_2 = 0, and merging returns Hairer's method exactly.
- ROWS (N, S): Fhat_3 = span{rho_0, rho_0 C, rho_1} = Fhat_2 = span{rho_0} (bhat = 0); (rho_0)_7 = -d_7(1-c_7)^2/2 != 0
  (column 7 of A is zero, p_0 = (1-t)^2/2), (rho_1)_7 = -d_7 p_1(c_7); so rho_0 C = c_7 rho_0 and
  rho_1 = [2 p_1(c_7)/(1-c_7)^2] rho_0. p_j formula re-derived from (J*)^2 t^j. Lemma 5: support of rho_0 in the class of
  c_7, entries sum to 0 (Fhat_2 orthogonal to E_0), so some i < 7 with (rho_0)_i != 0 and c_i = c_7. Correct.
- END/ROWSE (E, SE): dh_2 = 0 gives rho_0 = 0; Fhat_4 = span{rho_1, rho_1 C, rho_2} = Fhat_3 = span{rho_1}, rho_1 != 0;
  (rho_1)_7 = (dCA)_7 - d_7 p_1(1) = 0; support in {1..6}, at least two elements i < j, all with node mu = c_i. The
  equations (c_k - c_i) rho1_k = 0, rho_2 = lam rho_1, c_j = c_i and inequations (rho_1)_i, (rho_1)_j != 0 are valid.
  Correct.
- Inequations: c_1 != 0 (N, E), c_2 != 0 (S, SE), c_7 != 1 (N, S), d_7 != 0 (all), (rho_0)_i != 0 (N, S), (rho_1)_i,
  (rho_1)_j != 0 (E, SE): each follows from the branch definition or from the arguments above. Correct.
- **Exhaustiveness of the 41 systems.** Every method is in exactly one of N, S, E, SE (START = [c_1 = 0], END = [c_7 = 1]
  given bhat = 0). N: choose i < 7 in the support of rho_0 (6 systems N_i7). S: same (S_i7; S_17 has c_7 = c_1 = 0,
  allowed). E: choose i < j <= 6 in the support of rho_1 (15 systems). SE: same, and the pair (1, 2) is impossible because
  every SE method has c_2 != 0 while c_1 = 0 (14 systems). 6 + 6 + 15 + 14 = 41. Correct.
- **Rank splits (N).** F_4 = span{v, Cv, C^2 v, Av, u, Cu, nu_2 1} = span{v, Av, nu_2 1} with d_4 = 2. If Av != 0 then
  Av is not a multiple of v (Av = gamma v with v != 0 and A nilpotent forces gamma = 0), so nu_2 1 = al v + be Av; so
  "Av = 0 (C4a) or nu_2 1 = al v + be Av (C4b)" covers all cases (C4b does not impose Av != 0; it is a superset, fine).
  Rows: Fhat_4 = span{w, wC, wC^2, wA, rho_1, rho_1 C, rho_2} = span{w, wA, rho_2}, dh_4 = 2, same argument (R4a/R4b).
  The prepared C5 (S, d_5 = 2: F_5 = span{u, Au, nu_3 1}) and R5 (E, dh_5 = 2: Fhat_5 = span{rho_1, rho_1 A, rho_3})
  statements are also correct (not used).
- **Class of c_1 (N, case bb).** i >= 2: either no k >= 2 has c_k = c_1 (then FF gives v_k = 0 for k >= 2: flag
  K1only, a valid consequence), or some k does; k in {i, 7} gives c_1 = c_i = c_7 (run as R1_i, R1_7), otherwise
  k in {2..6} \ {i}. i = 1: the class of c_1 is {1, 7} exactly (then FF and ROWS give v_k = 0 and (rho_0)_k = 0 for
  k = 2..6, since c_7 = c_1 != c_k) or contains some k in {2..6}. Exhaustive. Note that the case c_1 = c_i = c_7 is kept
  inside N_i7 with the inequation (rho_0)_i != 0, not moved to N_17 (whose inequation is (rho_0)_1 != 0); that is right.

**As run** [M bookkeeping, `coverage.py`, `coverage.log`]: my own list of cases (above), each with the set of
constraints valid in that case; a run settles a case if it returned [1] and every flag it imposed is valid in the case
(node equalities compared as partitions). Flags read from the summary logs (or from the queue files when the summary line
lacks them; the flags in the summary and in the queue files never disagree). Result: **41 of 41 systems settled modulo
65521 and 41 of 41 modulo 1073741789**; no run on a main system returned a basis other than [1]. All runs are `8 7 lin`
(or `full`, a superset). Two summary lines lacked flags: `fN17bb` (65521; a timed-out run, not used) and `sN47k2bb`
(65521; remark 1 above, now rerun). I also scanned all `.out` files in the workstation's `~/rk_rkn_o8/ms/`: every one
contains [1] except the four positive controls (larger bases, as they should), the six runs the note lists as stopped
(E16, zE15, N17, N27, rN17bb, fN17bb, empty outputs) and `sN47k2bb_65521` (empty, remark 1).

The semantics of the flags were taken from `gen8.py`; I read its code for START, END, FF, TF, ROWS, ROWSE, K1only,
NU0z/RH0z, C4a/b, R4a/b, R<i>_<j>, c<k>=<v>, NZ... and each matches the equation of Section 2 (I did not otherwise test
`gen8.py`, which belongs to check B).

## 4. Tests on known methods [X, N] (`tests_methods.py`, `tests_methods.log`; own code `rknspaces.py`)

Spaces built from the spanning sets of `../../rkn/NOTES.md` 3.1; ranks exact (Fractions) or by SVD at 60 digits with
the gap printed. For every method: linear order p holds and order p + 1 fails; F_l and Fhat_k agree with the "formal
kernel" definition (combinations of word columns/rows whose polynomials cancel) for all l, k <= p + 1 (exact methods);
Fhat_k is orthogonal to E_l and Ehat_k to F_l for k + l <= p - 1 and not for some k + l = p; Lemma 1; Lemma 2;
uniqueness where claimed; Lemma 3(c), (d) (e_n orthogonal to Fhat_k, not in E_l for 2l <= p - 2; e_1^T orthogonal to
F_l, not in Ehat_k for 2k <= p - 2); all cuts (I), (II) with the Lemma 3 improvements (minimum slack 0, never negative);
membership of the dimension vector in `enum_dims.allowed(p, n, START, END)`.

Methods: Nystrom (4,3), (5,4) exact; a 60-digit (5,4) END-only method with c_1 = 0.87 (`s4_p5_fulllm_11_38`); the exact
(6,5) methods q12-q15 and Hairer-Wanner 1976, and a 60-digit (6,5) method (minimal, so every lemma applies); DEP 6(4)6FM
(6 stages, order 6; non-minimal); Hairer 1977 order 7 (20 digits) and a 60-digit 7-stage order-7 method (the (7,6)-case
analogs: minimal iff no (7,6) method exists); Hairer 1977 Table 7 and corrected DEP 1987b (exact, 8 stages, order 8) and a
60-digit 8-stage method (minimal iff no (8,7) method exists). All assertions pass. Findings:
- Lemma 6' analog: bhat = 0 at all these methods; at the minimal (6,5) and (5,4) methods it is forced (enumerator).
- Hairer's and DEP's 8-stage methods: START and END, A1 = c^2/2, bhat = 0, rho_0 = 0, d = 0 0 0 1 1 3 5 6, dh = 0 0 0 1 2 4 5 6;
  so d_3 = d_4 = 1 and **TF holds exactly** there (as the note's `ctrl_struct.py` says), with c_2 = 5/14 resp. 1/20 != 0.
  The 60-digit 8-stage method has d_4 = 2 and TF fails there [N] (so the test has teeth).
- FF, ROWS and ROWSE: their hypotheses (not START with d_3 = 1; not END with dh_3 = 1; dh_2 = 0 with dh_4 = 1) hold at no
  known method, so they cannot be tested on known methods; at every method tested the conclusions are false, consistent
  with the hypotheses being false. They rest on the hand derivation in Section 3 (short linear algebra).
- Negative controls: perturbing d_8 or abar_52 of Hairer's method by 1/1000 breaks 54 resp. 72 linear conditions and the
  orthogonality of Fhat_k and E_l at 21 pairs (d_8) resp. destroys A1 = c^2/2 (d_2 becomes 1); DEP 6(4)6FM's vector
  (d = 0 0 0 1 2 3, dh = 0 0 1 2 3 4) is allowed at (6,6) but not at (6,5), so the membership test can fail.

## 5. Files and reproduction

All in this folder: `enum_dims.py` (+ `enum_dims.log`: `python3 enum_dims.py p n` for (8,7), (7,6), (6,5), (5,4), (4,3),
(9,8), (8,8)), `ablation.py` (+ `.log`), `rknspaces.py` (spaces, words, polynomials, order conditions), `tests_methods.py`
(+ `.log`; reads `../../rkn/methods*/`), `coverage.py` (+ `.log`; reads `../../rkn/order8/summary_*.log` and
`queue_*.txt`), `ws/` (rerun of `sN47k2bb` modulo 65521: `.gen` record, msolve output [1], time log, PIDs). All laptop
runs take under 30 s. Workstation: one msolve run on core 44 (91 s, 1.44 GB, MemoryMax 16G), finished; folder
`~/rk_check_rkn8a/` there. No methods were found or needed, so there is no `methods/` folder.
