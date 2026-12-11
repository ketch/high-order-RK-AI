# d-sequences of both ends of the record explicit methods (orders 9-32)

Date: 2026-12-11. Supervisor, one quick computation. Label [N]: numerical rank; [I] ball arithmetic on the
coefficients of an exact method enclosed by an earlier [I] result; [P] short proof; [Q] quoted.

**Checked twice** (2026-12-11), both "holds with corrections": `../checks/end_profiles_a/CHECK.md` (check A) and
`../checks/end_profiles_b/CHECK.md` (check B). The corrections are applied below and marked "[corrected, check A]"
or "[corrected, check B]".

## What was computed

- **Start end** of a tableau (A, b, c): E_k = span{w(A,C)e : |w| <= k}.
- **Finish end**: E'_k = span{w(A^T,C)b : |w| <= k}.
- d_k = dim - (k+1), for k <= p/2 (lem:sep).
  [corrected, check A; corrected, check B] lem:sep (`writeup/proof/short_proofs.tex`) gives admissibility of the
  start end for 2k <= p, but of the finish end (row polynomials) only for 2k <= p-1. At even p and k = p/2 the
  finish end needs D(1), i.e. h = bA - b(I-C) = 0, and the reflection lemma (lem:reflection), with the step
  c_n = 1, b_n != 0. Numerically h = 0 holds in all files checked (max|bA - b(I-C)| <= 5.3e-56, orders 17-32,
  check A) and c_n = 1 to 1e-74 at order 20 (check B), so no number changes. This concerns the last finish entry of
  every even order (for example k = 16 at order 32) and k = 9 at order 18.
- No stage was dead (every stage is reached from a nonzero weight), so all stages are used.
- `endprof.py`: mpmath with 130 digits. Gram-Schmidt is run twice; a vector is new if its relative residual exceeds 1e-40.
- Separation between kept and rejected vectors:
  - **orders 12-29 and 31-32:** at least 29 decades. The smallest relative residual kept is 1.4e-18 or more for orders 12-28 and 1e-28 or more for orders 29-32. The largest rejected is at most 1e-44.
  - **order 30, weaker:** 5e-33 kept against 1e-44 rejected.
  - [corrected, check B] Check B does not see this separation at order 30, and finds no clean gap at large k for
    orders 30 and 32: the files are less accurate than their digit counts. Relative residuals of the order
    conditions of long words W, |b^T W(A,C) e - int W| / |int W| (int W = the exact value of the condition;
    check B, `logs/wordres<p>.log`): order 30 up to 4e-41, orders 31-32 up to 2e-49, order 29 1e-51, order 28 3e-56,
    order 20 2e-63. [corrected, check A] Check A reproduces the values, but at orders 30-32 and k >= 15 they rest
    on directions of relative size 1e-31 to 1e-37, i.e. on the last 30-40 digits of 80- to 110-digit data, and a
    level-by-level orthonormalization cannot decide them. See the note below the table.
  - **order 11** (Zhang's file has 35 digits): rerun with tolerance 1e-20; the separation is 2e-3 against 2e-32.
  - **order 10** (float64 file of Stepanov's design): rerun with tolerance 1e-7; the separation is 6e-5 against 3e-8.
- Files: `list.txt`. Output: `logs/ws_run1.log`. In that run, order 10 did not parse and order 11 used the wrong tolerance; the reruns are reported below.

## Results [N] (k = 1, 2, ...)

| p | stages | start d_1.. | finish d_1.. |
|---|---|---|---|
| 9 | 13 | 0 1 2 4 | 0 1 2 3 |
| 10 | 15 | 0 1 2 4 6 | 0 1 2 3 5 |
| 11 | 17 | 0 1 2 3 5 | 0 1 2 3 5 |
| 12 | 19 | 0 1 2 3 5 7 | 0 1 2 3 5 7 |
| 13 | 22 | 0 1 2 3 5 7 | 0 1 2 3 5 7 |
| 14 | 25 | 0 1 2 3 5 8 10 | 0 1 2 3 5 7 9 |
| 15 | 28 | 0 1 2 3 5 7 10 | 0 1 2 3 5 7 9 |
| 16 | 31 | 0 1 2 3 5 7 10 13 | 0 1 2 3 5 7 9 12 |
| 17 | 35 | 0 1 2 3 5 7 10 13 | 0 1 2 3 5 7 9 12 |
| 18 | 39 | 0 1 2 3 5 7 9 13 17 | 0 1 2 3 5 7 9 12 16 |
| 19 | 43 | 0 1 2 3 5 7 9 12 16 | 0 1 2 3 5 7 9 12 16 |
| 20 | 47 | 0 1 2 4 6 8 11 13 17 22 | 0 1 2 3 5 7 9 11 14 19 |
| 21 | 52 | 0 1 2 4 6 8 10 13 16 21 | 0 1 2 3 5 7 9 11 14 19 |
| 22 | 56 | 0 1 2 3 5 7 10 12 15 19 23 | 0 1 2 3 5 7 9 11 14 19 25 |
| 23 | 60 | 0 1 2 3 5 7 10 12 15 19 23 | 0 1 2 3 5 7 9 11 14 18 23 |
| 24 | 65 | 0 1 2 3 5 7 10 12 15 19 23 29 | 0 1 2 3 5 7 9 11 14 18 22 28 |
| 25 | 71 | 0 1 2 3 5 7 10 12 15 19 23 29 | 0 1 2 3 5 7 9 11 14 18 22 28 |
| 26 | 76 | 0 1 2 3 5 7 10 12 15 19 23 29 35 | 0 1 2 3 5 7 9 11 14 18 22 27 33 |
| 27 | 83 | 0 1 2 3 5 8 10 13 16 19 23 29 34 | 0 1 2 3 5 7 9 11 14 18 22 27 33 |
| 28 | 88 | 0 1 2 3 5 8 10 13 16 19 23 28 34 41 | 0 1 2 3 5 7 9 11 14 18 22 26 31 38 |
| 29 | 94 | 0 1 2 3 5 7 10 13 16 19 23 27 32 38 | 0 1 2 3 5 7 9 11 14 18 22 26 32 38 |
| 30 | 100 | 0 1 2 3 5 7 10 [13 16 19 23 27 32 38 45] | 0 1 2 3 5 7 9 11 14 18 22 26 31 37 [44] |
| 31 | 107 | 0 1 2 3 5 7 10 13 16 19 23 27 32 39 [45] | 0 1 2 3 5 7 9 11 14 18 22 26 31 37 [44] |
| 32 | 118 | 0 1 2 3 5 7 10 14 18 21 25 30 35 41 [48 55] | 0 1 2 3 5 7 9 11 14 18 22 26 31 37 [44 53] |

[corrected, check A; corrected, check B] **Entries in brackets are weak and not confirmed:** orders 30-32 at
k >= 15, the order-30 start end from k = 8 on, and in particular the order-32 finish value d_16 = 53. Details:
- order 30, start end: check B gets ... 10 14 19 26 38 ... (threshold 1e-35) or 0 1 2 3 5 7 10 13 16 19 23 28 35
  45 55 (threshold 1e-30), so the entries from k = 8 on are not confirmed. Check A reproduces them with raw word
  vectors, but at k = 15 the kept singular value is 8e-35.
- order 30, finish d_15: 44 or 43 depending on the threshold (check B); check A's orthonormalizing route gives 43
  and start 50 at k = 15.
- order 32, finish end: check B gets d_15 = 44 or 45 and d_16 = 59 or 62, all with accepted singular values near
  1e-40 (noise); **d_16 = 53 is neither confirmed nor refuted**. Check A reproduces 53 with raw word vectors (kept
  1.7e-31 against 2.1e-58), but its orthonormalizing route gives 55.
- order 31 at k = 15 and the order-32 start end: both checks reproduce these, check B with clean gaps (order 31
  finish d_15 = 44: kept 2.7e-25, rejected 4e-51; order 32 start: kept >= 3.3e-9, rejected <= 2e-44), but check A
  finds the order-31 finish value at k = 15 resting on a direction of relative size 2e-31. They are bracketed
  because they belong to the files of orders 30-32, whose word residuals are the largest.
Apart from the order-30 start end, none of this affects k <= 12 (check A); at the finish end k <= 14 is robust
(check B: kept >= 3.5e-18, rejected <= 6.3e-44 at order 30).

## Comparison

| k | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 | 13 | 14 | 15 | 16 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| lower bound for ends of tableaux with the fewest stages [Q] [corrected, check A] | 3 | 5 | 7 | 9 | 11 | 14 | 17 | 19 | 22 | 24 | 27 | 29 | 32 |
| best play, `game_search` (N(k)-k-1, N = number of stages) [Q] | 3 | 5 | 7 | 9 | 12 | 15 [M] | 18 [M] | 22 [M] | 26 [M] | | 35 [M] | | 44 [M] |
| least over the finish ends above [N] | 3 | 5 | 7 | 9 | **11** [I] | **14** [I] | 18 | 22 | 26 | 31 | 37 | 44 (weak) | 53 (unconfirmed) |
| least over the start ends above [N] | 3 | 5 | 7 | 9 | 12 | 15 | 19 | 23 | 27 | 32 | 38 | 45 (weak) | 55 (weak) |

Sources: the lower bounds for k <= 8 are from `../one_more/LEADS.md`; for k = 9-16 they are printed by `../growth12/count12.py` ("least d_k"). The best plays are from `../game_search/NOTES.md`, Section 3.
[corrected, check A] The bound 14 at k = 9 is proved in `../growth9b/NOTES.md`, Theorem 1 (checked twice); count12.py
only reprints it. The bounds of row 1 are proved for tableaux **with the fewest stages** for their order, and at the
finish end only when h = 0; they are not proved for all admissible systems.
[corrected, check A; corrected, check B] The entries marked (weak) or (unconfirmed) at k = 15, 16 rest only on the
bracketed entries of the table above (orders 30-32). The finish values at k = 8, 9 are [I] for the exact methods of
orders 20 and 23 (Observation 1).

**Observations [N]:**

1. **Finish ends meet the proved lower bound up to k = 9** [corrected, check A: the bound is proved for tableaux
   with the fewest stages, and the record methods are not known to have the fewest stages; so the finish ends
   reach the *values* of that bound]. At k = 8 and 9 they beat the game search:
   - d_8 = 11, i.e. dim E'_8 = 20, against 21 for the best play;
   - d_9 = 14, i.e. 24, against 25 [M].

   So, if this holds up, N(8) <= 20 and N(9) <= 24 [N] (upgraded to [I]+[P] below, check B). ~~With the proved bounds for tableau ends, the least
   dimension of a tableau end at k = 8 is 20.~~ [corrected, check A] This does not follow. The bounds d_8 >= 11
   (`../one_more/LEADS.md`, from `short_proofs.tex`) and d_9 >= 14 (`../growth9b/NOTES.md`, Theorem 1, p >= 18) are
   proved only for tableaux with the fewest stages (at the finish end, with h = 0); the record methods are not known
   to be minimal (order 20: 42 to 47 stages). What is established: ends of minimal tableaux have dim >= 20 at k = 8
   [Q], and an end of dimension 20 occurs in the (possibly non-minimal) record methods. The least dimension over all
   tableau ends is not determined, and N(8) = 20 does not follow either, since the bounds are not proved for all
   admissible systems.

   [corrected, check B] **Which N(k).** `../game_search/NOTES.md`, Section 0, defines N(k) as the least *number of
   stages* of a system admissible at k; `../growth_measure/NOTES.md` and this note use the least *dim E_k*. The
   finish end of the order-20 method has 47 stages, so by itself it bounds only the second. [corrected, check A;
   corrected, check B] Both checks find that the last 20 stages alone (24 for k = 9), reflected, form a system with
   exactly 20 (24) stages that is admissible at 8 (9) (check A, Section 6: methods of orders 20, 24, 28, 32 [N], where
   the last 19 (23) stages are not admissible; check B, Section 3: orders 20 and 23). So **N(8) <= 20 and N(9) <= 24 hold for both definitions.**

   [corrected, check B] **Labels.** Check B certified this with ball arithmetic around the exact methods of orders
   20 and 23 (balls of radius 2e-78 max(1,|x|), which contain the exact methods by the distances 4.8e-80 and 4.9e-80
   of `../checks/orders20_23_exact/CHECK.md`): nonzero minors give dim E'_8 >= 20 and dim E'_9 >= 24, and a dual bound
   (d'_k <= n - dim E_(p-1-k), with nonzero minors of the start end at lengths 11 and 10 at order 20, 14 and 13 at
   order 23) gives the upper bounds. So **dim E'_8 = 20 and dim E'_9 = 24 exactly** for both exact methods, and the
   minors on the last 20 (24) rows give the stage-count statements. Hence N(8) <= 20 and N(9) <= 24 are **[I]+[P]**
   for systems with real algebraic entries, resting on the existence proofs of the exact methods of orders 20 and 23
   (`../checks/orders20_23_exact/`, checked once). This does not use the quoted lower bounds. For the other orders
   these values stay [N].

   [corrected, check A] **Attribution.** The finish-end structure with d_8 = 11 was designed in
   `../moderate/explicit20to22/NOTES.md`, Sections 3-4 (two equal-node pairs in the opening, node pattern w, p, w, p
   of stages 12'-15', and the opening parameter at a root of a quintic, equation (*)), and the 15-stage opening that
   carries it was verified exactly in `../checks/orders20_23_exact/` (`logs/exact_opening20.log`). What is new here
   is the comparison with the game search (20 < 21 at k = 8, 24 < 25 at k = 9) and the tables of both ends.
2. **From k = 10 to k = 12 the finish ends equal the game's best plays** (18, 22, 26), and lie 1 to 4 above the proved bounds.
   (Check B: the k = 12 value 26 comes from orders 28-32, which have no existence proof, and the plays at k = 10-12
   are [M].)
3. **From k = 14 on, the finish ends fall behind the best plays** (37 against 35 at k = 14, 53 against 44 at k = 16), even though those plays are [M] and not lifted.
   [corrected, check B] The value 53 at k = 16 is not confirmed (see the note below the first table); 37 at k = 14
   is robust. Either way the ends are worse than the plays from k = 14 on.
4. ~~**The start ends are worse than the finish ends from k = 7 or 8 on, by 1 to 2**, except in the both-ends
   methods of orders 18 and 19.~~ [corrected, check A] **The start ends are never better than the finish ends except
   at order 22, k = 11 (23 against 25); from k = 7 on they are worse at most orders, by 1 to 4.** In detail (from the
   table above): the start end is worse already from k = 4 at orders 9, 10, 20, 21 (d_4 = 4 against 3) and from
   k = 6 at orders 14, 27, 28; the difference reaches 4 (order 32 at k = 9 and k = 12-15) and 3 (orders 20 and 28);
   the ends are equal at order 22 for k = 10, at order 23 for k = 11 and at order 29 for k = 13, 14.
   [corrected, check B] Order 18 is not an exception: its start end is worse from k = 8 on (start d_8 = 13,
   d_9 = 17 against finish 12, 16; it agrees up to k = 7). Only the order-19 method (and orders 11-13) has equal
   ends throughout. In the two-part methods, the start is the first part, built on a seed (file headers).

## Later notes

- [corrected, check B] **The joined bounds of `../game_search/NOTES.md`, Section 6, are unchanged** by these values.
  The bound S_lin(e+e'+2) <= N(e) + N(e') there (S_lin(p) = least number of stages of an explicit method satisfying
  the order conditions of order p for linear problems y' = M(t)y, `../connections/NOTES.md`; N = number of stages) is monotone in N; N(8) and N(9) enter only orders 18-20, where they give
  40, 44, 48 stages, above the project's methods with 39, 43, 47; the table's entries use e >= 14, where the ends
  are worse than the plays.
- The game search was later restarted from the exact order-20 opening and the plays of the record finish ends
  (`../game_search2/`, in progress, not checked).
