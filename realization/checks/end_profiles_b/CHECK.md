# Check B of `realization/end_profiles/NOTES.md` (d-sequences of the ends of the record methods)

Date: 2026-12-11. Independent checker B (an AI agent). I did not read `endprof.py` (only its file-parsing lines
11-12, to see the input format) and did not coordinate with checker A. Labels: [P] short proof given here;
[I] ball arithmetic (FLINT) on the coefficients of an exact method enclosed by an earlier [I] result;
[N] numerical rank decisions; [M] modular; [Q] quoted, not rechecked.

## Verdict: holds with corrections

The two main statements, d_8 = 11 and d_9 = 14 for the finish ends of the methods of orders 20-32, hold. For the
exact methods of orders 20 and 23 they can be upgraded from [N] to [I]+[P]: the reflected **last 20 stages** of
the exact 47-stage method of order 20 are a real 20-stage system admissible at 8, and its last 24 stages a
24-stage system admissible at 9 (Section 3). So N(8) <= 20 and N(9) <= 24 hold both for N = least dim E_k
and for N = least number of stages, for systems with real algebraic entries. The corrections concern
observation 4 (order 18), the definition of N, the labels, and some entries at large k for orders 30 and 32.

## 1. Corrections

1. **Observation 4 is wrong for order 18.** The start end of the order-18 method is worse than its finish end
   from k = 8 on: start d_8 = 13, d_9 = 17 against finish d_8 = 12, d_9 = 16 (the NOTES' own table says this
   too). Gaps behind the start values: smallest kept singular value 6.7e-7 at k = 8 against largest rejected
   3.4e-101 (`logs/p18.log`), and the dual bound (Section 2) gives the same 13. Only the order-19 method has
   equal start and finish ends (through k = 9). Suggested text: "except in the method of order 19 (equal
   through k = 9); in the method of order 18 they agree up to k = 7".
2. **Two definitions of N(k).** `../../game_search/NOTES.md` Section 0 defines N(k) as the least *number of
   stages* of a system admissible at k; `../../growth_measure/NOTES.md` and the NOTES under check use the least
   *dim E_k*. The finish end of the order-20 method has 47 stages and dim E_8 = 20, so by itself it bounds only
   the second quantity, while the joining theorem (Theorem 2 of `../../quadratic/construct/NOTES.md`) counts
   stages. This gap is closed here (Section 3): in game orientation the stages useful at some level are exactly
   the first 20 (k = 8) or 24 (k = 9), and the corresponding prefix is itself admissible (certified for the
   exact method). The NOTES should say which N is meant and cite this.
3. **Label.** "N(8) <= 20 and N(9) <= 24 [N]" can be stated as [I]+[P] for real systems, resting on the
   existence proof of the order-20 method (`../orders20_23_exact/CHECK.md`, one check; it certifies that the
   stored file `s20_47_a.txt` (removed 2026-12-12; kept copy `search/solutions/s47_p20_cgpt.txt`; see realization/cleanup/METHODS.md) is within 4.8e-80 of an exact method with real algebraic coefficients). The same
   holds for the order-23 method. A eta = C eta (D(1) of the tableau) holds to 1.6e-70 but is not certified
   (it is not part of admissibility; it is needed for Corollary 3 / `env.verify`).
4. **Orders 30 and 32 at large k: entries not confirmed.** With my route (SVD of projected candidates), the
   rank decisions at large k for the order-30 file and at k = 15, 16 for the order-32 file depend on the
   threshold, with singular values spread between 1e-26 and 1e-44 and no clean gap:
   - order 30, start end: threshold 1e-35 gives ... 10 14 19 26 38 ..., threshold 1e-30 gives
     0 1 2 3 5 7 10 13 16 19 23 28 35 45 55; the NOTES give ... 23 27 32 38 45. I cannot confirm the order-30
     start entries from k = 8 on.
   - order 30, finish end: d_15 = 44 at threshold 1e-35 (kept 1.1e-31) and 43 at 1e-30. k <= 14 is robust
     (kept >= 3.5e-18, rejected <= 6.3e-44).
   - order 32, finish end: d_15 = 44 (threshold 1e-40) or 45 (1e-45); d_16 = 59 or 62, both with accepted
     singular values near 1e-40, i.e. noise. **The NOTES' d_16 = 53 is not confirmed** (nor refuted). The start
     end of order 32 agrees with the NOTES with clean gaps at threshold 1e-40 (kept >= 3.3e-9, rejected <= 2e-44).
   - Cause: the files are less accurate than their digit counts. Word residuals |b^T W e - int W| relative to
     |int W| for long words (`logs/wordres*.log`): order 30 up to 4e-41, orders 31, 32 up to 2e-49,
     order 29 1e-51, order 28 3e-56, order 20 2e-63. A direction kept with a singular value of 1e-22 is then
     known only to about 1e-26 relative, which spoils later levels. The NOTES' report "order 30: 5e-33 kept
     against 1e-44 rejected" does not match what I see; checker A or the supervisor should recheck these
     entries with the threshold tied to the word residuals.
   This affects only Observation 3 (the k = 16 value 53) and the order-30 rows; the least finish value
   d_15 = 44 is robust from the order-31 method (kept 2.7e-25, rejected 4e-51), unless order 30 really gives 43.
5. **Citation for k = p/2 at the finish end.** The NOTES compute d_k = dim - (k+1) "for k <= p/2 (lem:sep)".
   lem:sep (`writeup/proof/short_proofs.tex`) gives unique polynomials for the start end when 2k <= p, but for
   the row side (the finish end) only when 2k <= p-1. At even p and k = p/2 the finish end needs the extra
   step c_n = 1, b_n != 0 (the reflected analogue of "P(0) eta_1 = 0"). Numerically all ends I computed are
   admissible at every k <= p/2 (admissibility residuals <= 1e-28 except the noisy order-30 start end), and
   c_n = 1 to 1e-74 in the order-20 method, so no number changes; the citation should be adjusted.

## 2. Recomputation by another route [N]

`spans_b.py`. For each end, level by level: candidates [L1 Q, C Q] (L1 = A for the start, A^T for the
finish; Q an orthonormal basis of E_(k-1)), each scaled to norm 1 and projected twice; SVD; singular values
above a threshold tau are new directions. The polynomial of every basis vector is carried along (J or
J* p = int_t^1 p, and t), and for every rejected right singular vector the polynomial combination must vanish
(admissibility residual). mpmath, 100-140 digits (340 for the 310-digit file).

- **d-sequences:** for orders 9, 11-29 and 31 both ends agree with the NOTES' table entry by entry
  (`summarize_b.py` output in Section 6). Orders 30 and 32: see correction 4. Order 10 (float64) not done.
- **Gaps for the claim, finish end, k = 8 and 9** (smallest kept / largest rejected singular value):
  order 20: 7.3e-2 / 7.3e-65 and 1.7e-5 / 2.7e-63; orders 21-32: kept >= 5e-12, rejected <= 4e-48 in every
  case (e.g. order 32: 7.2e-2 / 2.4e-50 and 1.7e-7 / 2.4e-50).
- **Precision test, order 20.** The 310-digit tableau `s47_310.txt` (removed 2026-12-12; kept copy `search/solutions/s47_p20_cgpt.txt`; see realization/cleanup/METHODS.md) (midpoints of the 4000-bit enclosure of
  `../orders20_23_exact/`) gives the same sequences with identical kept singular values, while all rejected
  ones drop from about 1e-65 to about 1e-295. So the rank drops follow the accuracy of the coefficients.
- **Dual bound (row form).** [P] For a tableau of order p, every u = w''(A,C)e with |w''| <= p-1-k is a row
  of order k of the finish end: u^T w(A^T,C) b = b^T (w^rev w'')(A,C) e = int_0^1 [w(J*,t)1] g dt, with g the
  polynomial of u (J* is the adjoint of J in L^2(0,1)). Rows of order k are exactly the vectors orthogonal to
  F'_k, and for 2k <= p-1 the end is admissible (pair with C^j e, j <= k) so dim E'_k = k+1+dim F'_k. Hence
  **d'_k <= n - dim E_(p-1-k)** (start end at the complementary length), and symmetrically for the start end.
  Numerically the bound equals the direct value at k = 8, 9 for all orders 18-28 (e.g. order 20: dim E_11 = 36,
  dim E_10 = 33, bounds 11 and 14), and for the start ends of orders 16-24, 27, 28 at k = 5..8. For orders
  >= 29 the long start spans (lengths 15-21) are dominated by noise (correction 4) and the bound is useless.
- **Stage orders through the row form** (`compress_b.py`, game orientation, order 20): orders h_m of stages
  1..20 at k = 8: 8, 1, 2, 3, 4, 4, 5, 5, 6, 6, 7, 7, 8, ..., 8; so 1, 1, 1, 2, 2, 2, 2 stages of orders
  1..7 and d_j = #{m : h_m < j} = 0 1 2 3 5 7 9 11. The best play of the game search has 1, 1, 1, 2, 2, 2, 3
  ([Q], Section 3 of `../../game_search/NOTES.md`): the end saves one stage of order 7. At k = 9 the counts of
  orders 1..8 are 1, 1, 1, 2, 2, 2, 2, 3. Identical for the order-23 method.

## 3. Exact statements [I]+[P] (`cert_b.py`)

Ball arithmetic (FLINT, 1600 bits). Every coefficient of the stored files `s20_47_a.txt` (removed 2026-12-12; kept copy `search/solutions/s47_p20_cgpt.txt`; see realization/cleanup/METHODS.md) and `erk23_60_a.txt` (removed 2026-12-12; kept copy `search/solutions/s60_p23_cgpt.txt`; see realization/cleanup/METHODS.md)
is replaced by a ball of radius 2e-78 max(1, |x|), which contains the exact method by the [I] distances
4.8e-80 and 4.9e-80 of `../orders20_23_exact/CHECK.md`, Section 1. Words are chosen numerically; the
determinant of a D x D minor of the word columns is then evaluated in balls; 0 not in the ball proves rank >= D.

| method | span | D | determinant (ball) | consequence for the exact method |
|---|---|---|---|---|
| order 20 | finish, words <= 8 | 20 | 9.76e-52 +/- 1.1e-102 | dim E'_8 >= 20 |
| | finish, <= 9 | 24 | -9.35e-69 +/- 1.6e-117 | dim E'_9 >= 24 |
| | start, <= 11 | 36 | 2.21e-127 +/- 2.8e-158 | d'_8 <= 47 - 36 = 11, so dim E'_8 <= 20 |
| | start, <= 10 | 33 | 1.50e-108 +/- 1.5e-141 | d'_9 <= 14, so dim E'_9 <= 24 |
| | finish <= 8, rows = last 20 stages | 20 | 1.52e-70 +/- 1.5e-124 | see below |
| | finish <= 9, rows = last 24 stages | 24 | 2.03e-82 +/- 9.0e-132 | see below |
| order 23 | finish <= 8 / <= 9 | 20 / 24 | -2.71e-81, -6.40e-106 (radii < 1e-125) | dim E'_8 >= 20, dim E'_9 >= 24 |
| | start <= 14 / <= 13 | 49 / 46 | 1.30e-267 +/- 3.4e-273; -3.23e-246 +/- 7.3e-254 | dim E'_8 <= 20, dim E'_9 <= 24 |
| | finish <= 8 / <= 9, rows = last 20 / 24 stages | 20 / 24 | 7.05e-105, -2.42e-130 (radii < 1e-155) | see below |

So **dim E'_8 = 20 and dim E'_9 = 24 exactly** for both exact methods (lower bounds by minors; upper bounds by
the dual bound of Section 2, which uses only the exact order conditions). This does not use the quoted lower
bounds d_8 >= 11, d_9 >= 14.

**Twenty stages** [P]. Let pi be the restriction to the last M stages of the tableau. Since (A^T v)_i involves
only v_j with j > i, the restriction of w(A^T,C)b is the same word evaluated on the last M stages alone. If the
minor on these M rows is nonzero, pi is injective on E'_k, so a relation among the restricted words is a
relation among the full words, which by admissibility of the full end (exact order 20 >= 2k+1) has zero
polynomial. Hence the last M stages, reflected (below), are a system with M stages, admissible at k, with
dim E_k = M. With M = 20, k = 8 and M = 24, k = 9 this gives **N(8) <= 20 and N(9) <= 24 as stage counts, over
the real algebraic numbers.** On these stages the weights are nonzero (smallest |b_i| = 4.45e-10 for order 20,
1.23e-11 for order 23, far above the ball radii), nodes repeat (pairs at 0.0374, 0.3727, 0.4596, 0.5987, 0.9063
for order 20), and c = 1 occurs once.

## 4. The game's verifier (`game_verify_b.py`)

**Orientation** [P]. The finish end consists of w(A^T,C)b with polynomials w(J*,t)1. With s = 1-t, J* becomes
J (integration from 0) and t becomes 1-s. Reversing the stage order makes A^T strictly lower triangular. So the
game system is A' = R A^T R, c' = 1 - R c, eta' = R b (R = reversal), and w(A',C')eta' = R w(A^T, 1-C) b has
polynomial w(J,s)1. Words in (A^T, C) and (A^T, 1-C) of length <= k span the same spaces with the same relations
(affine change of one letter), so dim E_k and admissibility are the same.

**Port of `env.verify`** (closure of (eta,1) under (A,J), (C,t), numerical ranks), order 20, 47 stages:
k = 8: dim E_8 = 20, admissible, |A eta - C eta| = 1.6e-70; k = 9: dim E_9 = 24, admissible. Per step the
smallest kept singular value (relative) is >= 3.4e-5 and the largest rejected <= 1e-63. The first game stage has
node c'_1 = 1 - c_47 = 2e-74 (the game's stage 1 has node 0) and eta'_1 = b_47 = 0.0144; eta' has 17 zero
entries, all at game stages 29-46, i.e. among the stages removed in Section 3. The 20- and 24-stage prefixes
(replayed stage by stage with Lemma A (iii), `compress_b.py`) pass the same port with the same d-sequences.

**What `env.verify` needs that a numerical system cannot give.** It works modulo P with exact integer data,
and decides dim E_k, admissibility and A eta = C eta by exact ranks and equalities. All three depend on exact
linear relations (dim E_8 = 20 < 47, the polynomial of each relation, D(1)). On the rationalized decimals of the
47-stage system, `env.verify` itself returns (47, False, False) at k = 8 and 9: the rounding errors destroy all
relations. Also, `env.verify` does not check that the number of stages equals dim E_k (correction 2). A modular
test of these ends would need exact coefficients (not available; the exact methods are defined by Krawczyk
boxes), so I used ball arithmetic instead (Section 3), which can prove the rank lower bounds; the upper bounds
come from the dual bound of Section 2.

## 5. Observations, read critically

- **Observation 1** holds, now with exact methods (Section 3). "With the proved bounds for tableau ends, the
  least dimension of a tableau end at k = 8 is 20" depends on the quoted bound d_8 >= 11 [Q], which (per the
  game-search checks) is proved for tableaux, not for all admissible systems; so N(8) = 20 is still open.
- **Observation 2** holds numerically at k = 10, 11 (orders 23-27: kept >= 1e-11, rejected <= 5e-47).
  The k = 12 value 26 comes from orders 28-32, which have no existence proof, and the game's plays at
  k = 10-12 are [M].
- **Observation 3**: the k = 14 value 37 is robust (orders 28-32); the k = 16 value 53 is not confirmed
  (correction 4). Either way the ends are worse than the plays from k = 14 on.
- **"Could the joined bounds of game_search Section 6 only improve with better plays?"** The bound
  S_lin(e+e'+2) <= N(e) + N(e') is monotone in N, so any admissible system with fewer stages can only lower
  it, provided it meets the hypotheses of Section 6 there (real nodes; nonzero eta entries for z = 1; z_s != 0 for
  ordinary tableaux). The new values change no entry of that table: N(8), N(9) enter only orders 18-20, where
  they give 40, 44, 48, above the project's methods with 39, 43, 47 stages; the table's entries use e >= 14,
  where the ends are worse than the plays. In fact the record methods are themselves joined systems (first part
  plus second part), which explains why their ends are good at k <= 9 and not beyond.
- **"N(8) <= 20" for numerical methods.** Not justified by numerics alone (a numerical rank drop can be a tiny
  nonzero singular value of the exact method). It is justified by the exact methods of orders 20 and 23
  (Section 3). Exact methods with existence proofs also exist at orders 21, 22, 24-27 (README; checks in
  `../orders16_21_exact/`, `../order22_exact/`, `../orders24_25_exact/`, `../orders26_27_exact/`); their
  numerical ends have the same d_8, d_9, but I certified only orders 20 and 23.

## 6. Files and runs

Workstation, one process each, `ulimit -v` 8 GB, about 80 minutes in all (peak memory below
100 MB). All jobs finished; nothing is running.
- `spans_b.py`: d-sequences, gaps, admissibility residuals, dual bounds. Logs `logs/p<p>.log`, reruns
  `p30_t30.log`, `p31_t40.log`, `p32_t40.log`, `p20_310.log` (310-digit tableau).
- `summarize_b.py logs ../../end_profiles/NOTES.md`: comparison with the NOTES (all True except the
  order-30 start end and the order-32 ends at threshold 1e-45; the dual column is False for every order only
  because the bound is not sharp at small k or exceeds the direct value at k = p/2, or is spoiled by noise at
  orders >= 29; Section 2 lists where it is sharp).
- `cert_b.py`: ball-arithmetic minors; `logs/cert20.log`, `cert23.log`, `cert20_last.log`, `cert23_last.log`.
- `game_verify_b.py`: port of `env.verify` and `env.verify` modulo P (needs `../../game_search/env.py`);
  `logs/game20.log`.
- `compress_b.py`: stage orders, useful levels, replay of the useful stages; `logs/compress{20,23}_k{8,9}.log`.
- `wordres_b.py`: word residuals; `logs/wordres<p>.log`.
- `run_core19.sh`, `run_core20.sh`, `run_stage2_core19.sh`, `run_stage3.sh`: the drivers (run from a copy of the
  repository files in `~/rk_check_endprof_b/src`; paths in the logs are relative to it).
