# Check B of `realization/dirk/order18_30/NOTES.md` (DIRK, order 18 with 30 stages)

Date: 2026-12-11. Independent checker B (one AI agent). Not peer reviewed. Another checker (A) works independently; we
did not coordinate. All code here is my own; I did not import or copy the note's scripts. I read the note's
`open_k.cpp` and `../../dirk/lower2/open.cpp` only to learn which acceptance rules the note's searches used (Section 4
below), after my own code was written, and compared with `../dirk_lower2b/bounds2b.py` and the note's logs only after
my own results were in.
Labels: [P] checked by hand; [X] exact computation; [M] modulo a prime; [N] numerical (high precision); [Q] quoted;
[H] heuristic.

The note does not claim that DIRK(18,30) is impossible, and nothing here changes that: **the lower bound stays 30**.

## Verdicts

| section | verdict |
|---|---|
| A (type-N bounds p = 12..22; type O of optimal methods at p = 12..16) | **correct** [X] (own evaluator); two small wording points (corrections 1, 2) |
| 1 (Prop. 1: what 30 stages force; K9) | **correct** [P] for the algebra I checked; K9 recomputed exactly [X]; the role of K9 **confirmed numerically on the four stored 32-stage order-18 tableaux** [N], which satisfy the count with equality; "no stored method of order 18-22 has d_9 = 11 at an end" **correct** [N] for all 16 stored files (the note's log covers 10 of them, correction 4) |
| 2 (tools for DIRK tableaux) | **correct** where checked: (Z) identity [X], (X), (Fa), (Mo) [P], the (Mo) counterexample [X]. (KK) **can be strengthened**: Q has no real root, so (KK) holds at implicit stages of real tableaux (correction 5). Lemma 3_D not checked in detail by me |
| 3 (map of ingredients) | dimension consequences **correct** [P]; the node-set example is right only as multisets (correction 6) |
| 4 (single ends mod 17, 19) | **reproduced** [M]: 20-stage ends with d_9 = 11 exist mod 17 and 19 (7 of 7 built 14-stage ends extend; 6 degenerate, 1 with the note's v0 structure and faithful to stage 20); structure and node prediction reproduced; explicit control depends on the acceptance rule (correction 7); K9 degenerate mod 13, 17 (correction 8) |
| stored records (c_1, a_11, first row, origin rows) | **correct** [N]: every stored DIRK tableau of orders 14-22 (29 files) has a literally zero first row, the origin-row space is exactly <e_1>, and the origin-column space is exactly <e_n> |

(Section 4 verdict and the list of corrections are at the end.)

## A. Lower bounds with an end of type N

`bounds_own.py` (log `logs/bounds_own.log`) evaluates the counts of `../../dirk/lower/NOTES.md` ([D]), proof of
Theorem 10, with the minimal dimension sequences from [D] Lemma 4(e), Lemma E, Lemma B(i) (type O) and
`../../dirk/lower2/NOTES.md` ([L2]) Theorem 2 (type N: d_5 >= 5, d_k >= 2k-5), plus [L2] Theorem 1 and FINDINGS 50
(neither binds for p <= 22). For even p and one end of each type both possible pairings are evaluated
((q+1)+d_q(O)+d_(q-1)(N) and q+d_q(N)+d_(q-1)(O)) and the larger is taken; it is always the first.

| p | 12 | 13 | 14 | 15 | 16 | 17 | 18 | 19 | 20 | 21 | 22 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| OO (general bound) | 15 | 18 | 20 | 23 | 25 | 28 | 30 | 33 | 35 | 38 | 40 |
| ON | 17 | 19 | 22 | 24 | 27 | 29 | 32 | 34 | 37 | 39 | 42 |
| NN | 18 | 21 | 23 | 26 | 28 | 31 | 33 | 36 | 38 | 41 | 43 |
| best known [Q, README] | 15 | 18 | 20 | 23 | 26 | 29 | 32 | 36 | 39 | 43 | 47 |

[X] Identical to the note's table and to `logs/typeN_bounds.log` (which imports `bounds2b.py`; compared afterwards).
Lower orders: OO, ON, NN = 3q-4, 3q-3, 3q-3 at p = 2q = 6, 8, 10 and 3q-2, 3q-2, 3q-1 at p = 7, 9, 11, as stated.
Hand check of the p = 18 entries: ON = 10 + d_9(O) + dh_8(N) = 10+11+11 = 32, NN = 9+13+11 = 33, as in Prop. 1(a).

So the consequence "every DIRK method of order p with the fewest stages has type O at both ends" holds for p = 12..16
given the quoted methods (the type-N bound exceeds the best known count by 2, 1, 2, 1, 1), and for p = 6, 8, 10 given
Zhang's methods with 5, 8, 11 stages [Q]. p = 17, 18 conditional statements: correct.

Low-order remarks, exact (`examples_exact.py`, `logs/examples_exact.log`) [X]: the implicit midpoint rule (1 stage,
a_11 = c_1 = 1/2) has order 2 and type N; backward Euler has order 1 and type N; explicit Euler has order 1 and type O.
So at p = 2 the type-O statement is false, and at p = 1 it is false as well (backward Euler is an optimal method of
type N); "trivially" in the note should say "false, trivially" (correction 2).

## 1. Proposition 1 and K9

**K9 [X]** (`k9_own.py`, `logs/k9_own.log`, sympy, derived from the conditions in the proof of 1(c): P(0) = 0,
deg P <= 9, <t^a (1-t) P> = 0 for a <= 7, a one-dimensional space):
K9 = t - 44t^2 + 616t^3 - 4004t^4 + 14014t^5 - 28028t^6 + 32032t^7 - 19448t^8 + 4862t^9, equal to the note's.
<t^a K9> = 1/90 for a = 0..8 (so the factor 90 b_30 is right); all nine coefficients nonzero; gcd(K9, J K9) = t;
K9 = t L_8 with L_8 = (1/9) P_8^(1,1)(2t-1); the shifted Legendre polynomial of degree 9 is 1 at t = 1 (used in 1(d)).

**Hand checks [P].** (a), (b): the counts n >= dim E_9 + dh_8 (O,O: 10+11+9 = 30; O,N: 32; N,N: 33), d_7 = 7 from
d_8 = 9 and Lemma B(i), dim Ann(F_8) = 21 = dim Eh_9, the normalization x_1 = 0 at the end. (c): v e = omega(1) b e,
<t^a P> = b_30 for a <= 8 (pairing needs a+9 <= 17), P = 90 b_30 K9, e - P(C)eta in F_9. (d): the formula
dim{x in Ann(Y): x = 0 on 1..s} = 30-s-dim Y+dim{y in Y: y = 0 after s}; the identification of Ann(E_8) cap
{vanishing at 30} with Fh_9 (the weight of a row of Ann(E_8) is a multiple of the shifted Legendre polynomial of
degree 9, which is 1 at t = 1); the four formulas. No error found.

**The role of K9 on stored methods [N]** (`k9_stored.py`, `logs/k9_stored.log`, mpmath, 100 digits). Prop. 1(c) needs
only type O at the end and E_9 = Ann(Fh_8), i.e. n = dim E_9 + dh_8. The stored 32-stage order-18 tableaux satisfy this
with equality at both ends: (d_9, dh_8) = (13, 9) gives 10+13+9 = 32, and (dh_9, d_8) = (12, 10) gives 10+12+10 = 32
(dimensions from `logs/stored_methods.log`). So Prop. 1(c) applies to them, and it holds:

| tableau (p = 18, n = 32) | end | dist(e_n, E_9) | rel. diff. of poly(e_n) from 90 b_n K9 | rows on 2..n-1 orthogonal to F_9, applied to K9 | same for t^9 / shifted Legendre P_9 / K9+t^9 |
|---|---|---|---|---|---|
| s32_p18_first | left / right | 5e-90 / 7e-84 | 1e-88 / 4e-83 | 2e-101 / 2e-88 | >= 1e-10 / >= 1e-3 |
| s32_p18_second | left / right | 1e-89 / 2e-83 | 7e-88 / 9e-83 | 3e-101 / 5e-88 | >= 1e-10 / >= 1e-3 |
| s32_p18_small | left / right | 1e-90 / 2e-84 | 6e-89 / 1e-83 | 1e-101 / 5e-88 | >= 1e-10 / >= 1e-3 |
| lin18_s32_a | left / right | 1e-89 / 9e-89 | 6e-89 / 1e-89 | 4e-94 / 7e-93 | >= 5e-7 / >= 1e-4 |

(The reflected tableau has b_n = eta_1 = 1.) The control polynomials are not killed (the smallest control value,
1.2e-10 for the Legendre polynomial at the left end, is 90 orders of magnitude above the K9 value). At order 19-22 the
statement is not claimed, and as expected e_n is not in E_9 at the left ends (distance 0.3 to 0.8; at p = 19 this is
[D] Lemma 3(c)) and K9 is not killed there. (A side observation: at the order-17 tableau s29_p17_first e_n is in E_9
and K9 is killed at both ends to 1e-95, although the polynomial of e_n is not 90 b_n K9; not pursued.)

**End dimensions of stored methods [N]** (`stored_methods.py`, `logs/stored_methods.log`; d_k = dim S_k - (k+1), S_k
the span of the pairs (w eta, w(J,t)1) for |w| <= k; numerical ranks with a gap: every kept residual >= 1.9e-17, every
discarded one <= 5e-85, over all 29 files; caterpillar residuals <= 3e-90 for all words of length <= p-1).
d_6..d_9 at (left; right):

| files | p | n | left | right |
|---|---|---|---|---|
| lin18_s32_a, s32_p18_first/second/small | 18 | 32 | 5,7,10,13 | 5,7,9,12 |
| s36_p19_first/second | 19 | 36 | 5,7,9,13 | 5,7,9,12 |
| s40_p20_first, s39_p20_first/second | 20 | 40, 39 | 5,7,9,13 | 5,7,9,12 |
| s45_p21_first | 21 | 45 | 5,7,9,13 | 5,7,9,12 |
| s43_linear_p21, s43_p21_first/second | 21 | 43 | 5,7,9,12 | 5,7,9,12 |
| s47_linear_p22, s47_p22_first | 22 | 47 | 5,7,9,12 | 5,7,9,12 |

So **no stored method of order 18-22 has d_9 = 11 at an end; the smallest d_9 is 12** (the note's claim). The values
agree with the note's `logs/dims_stored.log` for the 10 files listed there; that log does not contain the three record
order-18 tableaux in `order18b/`, s36_p19_second or s43_p21_second (correction 4). Lower orders (for reference): order
14 and 15: 5,7,10 at both ends; order 16 (25 stages, linear) 5,7,9,12 both ends; order 16 (26) and 17 (29): left
5,8,10,13, right 5,7,9,13 (16) or 5,7,9,12 (17); order 17 (28 stages, linear) 5,7,9,12 both ends.

## 2. Tools for DIRK tableaux

- (R) moment identities and the (Z) row identity rZ = ka^2 r + L(C-y+ka) + (L-M)A + ka M: [X] for a generic 4 x 4
  lower triangular A (sympy), and the entry of rZ at the last stage of r is ka^2 r_m; Z_ii = a_ii^2.
- (X)(i), (X)(ii), (Fa), (D), exchange of stages: [P], no error.
- (Mo), DIRK version (Zx = ZCx = 0): [P]. The two equations at the first nonzero entry of Cx give a_ii = c_i = 0 [X].
- **(Mo) negative control [X]:** A = [[0,0],[1,1]], C = diag(0,2), x = (1,1): Cx = Ax = (0,2), Zx = 0, ZCx = (0,2) != 0,
  c_2 = 2 a_22. Confirmed; the same with an origin stage in front (x = (0,1,1), x_1 = 0) also works, so the example
  also fits the setting of Section 2 (columns vanishing at stage 1). It shows that the *argument* of [16b] (Mo) fails
  for lower triangular A; it is not a counterexample inside an order-18 tableau (the note does not claim that).
- **(KK) [X]:** Q(x) = sum_j K9_j j! x^(j-1) = 1764322560x^8 - 784143360x^7 + 161441280x^6 - 20180160x^5 + 1681680x^4
  - 96096x^3 + 3696x^2 - 88x + 1 is irreducible over Q and has **no real root** (sympy real-root isolation; its minimum on
  the reals is about 0.0025 near x = 0.0715). So for a real tableau Q(ka) != 0 for every diagonal entry ka, and (KK)
  holds at every stage, implicit or explicit. The note's "[whether its roots matter was not examined]" and the table
  entry "implicit: open" can be replaced by this (correction 5). (Over C, or modulo primes, Q has roots: modulo 19 the
  root 11, modulo 31 the roots 8 and 25; none modulo 13, 17, 23.)
- Lemma 3_D: not checked in detail by me (outside check B's focus).

## 3. Map of the ingredients

[P] The consequences of Section 1(d) under (T_D) (dim L_9(s) = 21-s for s <= 19, dim L_8(s) = 18-s for s <= 17), the
shift by one stage on the left and none on the right, and therefore the triples {15,16,17} (left) and {14,15,16} (right)
and the two common stages 15, 16 follow from the formulas; their use is correctly marked [H].
The example "node sets {1,1,0} on 15,16,17 and {0,0,1} on 16,15,14 are compatible on the common stages 15, 16" is true
only when the node sets are read as multisets placed in some order ([16b], Step 5, says "in some order"): for example
left (15,16,17) = (1,0,1) and right (16,15,14) = (0,1,0). In the order as written, stage 15 would get the nodes 1 and 0
[X] (`examples_exact.py`). Correction 6.

## 4. Single ends modulo primes

Own builder `endmod.py` (type-O ends over F_P from the definitions: for fixed (a_mm, c_m) the entries at stage m of
all words of length <= 9 are affine in the row (a_m1..a_m,m-1), so "order >= j" is an affine linear system; eta = 1;
a stage is accepted only if the words still span; d_k recomputed from scratch on the result), `structure.py` (U_k(m),
Q_1, Q_2, the v0 model, all pairs for stages 13 and 14), `v0model.py`.

Results so far [M]:
1. **Structure of general-position ends at P = 17** (laptop test, one end reaching stage 14, `structure.py` first
   version): d_3..d_9 = 1,2,3,5,7,9,11 with orders 2,3,4,5,5,6,6,7,7,8,8; dim U_6(10..13) = 2,1,1,0; U_6(11) = U_6(12)
   = <v0>; U_7(12) = Q_1(v0) (dim 3); U_8(12) = Q_2(v0) (dim 6); U_9(12) = T_9. As in the note's item 2.
2. **Node prediction**: the v0 model gives the nodes {0, 14, 16}; of the 289 pairs for stage 13, 206 solve the linear
   equations, but only (a,c) = (0,14), (0,16) keep the words spanning (explicit, nodes y1, y2 of the model); stage 14
   after (0,16) is (0,14) only, and after (0,14) it is (0,16) only. As in the note's items 3 and 5.
   **Negative control of the model**: with a random v in place of v0 the model gives only the node 0.
3. **20-stage ends with d_9 = 11 (workstation runs, 2026-12-11/12; `logs/ws/`, `summarize.py`).** `structure.py` built
   14-stage DIRK ends (orders 2,3,4,5,5,6,6,7,7,8,8,9,9, no filter, 500 s per seed, 8 seeds per prime) and searched
   20-stage extensions (stages 15..20 of order >= 9, depth-first over all pairs, at most 30 nodes), once without and once
   with the faithfulness filter (R_8(m) acts injectively on T_8 for m <= 18 and R_9(m) on T_9 for m <= 20; the KZERO
   conditions of the note's item 4).
   - P = 17: 3 of 8 seeds gave 14-stage ends, P = 19: 4 of 8. **All 7 extend to 20 stages** with orders >= 9 at 13..20,
     and d_8 = 9, d_9 = 11 recomputed from scratch [M]. So **generic DIRK ends with d_9 = 11 and 20 stages exist**
     (note's item 1), at both primes.
   - But 6 of the 7 are degenerate: dim U_6(10..12) = 3 or 4 (no v0), and the rows of R_9 stop acting injectively
     (dim U_9(m) stays at 6-9 from stage 14 or 15 on); they fail the faithfulness filter at stage 14.
   - **One end (P = 19, seed 6) has exactly the note's structure**: dim U_6(10..13) = 2,1,1,0; U_7(12) = Q_1(v0);
     U_8(12) = Q_2(v0); U_9(12) = T_9; model nodes {0, 8, 13}; stages 13 and 14 are explicit with node 13 (of the 289
     pairs, one is accepted at stage 13 and one at stage 14). It **extends to 20 stages with the faithfulness filter**,
     with dim U_9(12..20) = 9,8,7,6,5,4,3,2,1 [M]. This reproduces the note's item 4 control (complete faithful ends
     without K9 exist), on one sample.
   (Earlier laptop sample, P = 17: an end of this type with nodes {0,14,16} had no stage 15.)
4. 12-stage heads in general position often have U_6(12) = 0 (3 of 4 samples) and then admit at most one stage 13 and
   no stage 14. So the structure of item 2 describes the ends that can be extended, not every general-position head;
   the note's samples were extendable (14-stage) dumps, so its wording "every sample looked at" is right for them.
5. **Explicit control.** Explicit ends (all a_ii = 0, orders 1,2,3,4,4,5,5,6,6,7,7, then >= 8), same runs.
   - Without a filter (2 seeds per prime): 3 of 4 reach 20 stages with d_8 = 11 (d_9 = 15), all degenerate (dim U_8(m)
     stays 7 from stage 13 on) and failing the faithfulness filter at stage 14; the fourth stops at 14.
   - With the faithfulness filter on every prefix (R_7(m) faithful for m <= 17, R_8(m) for m <= 20; 4 seeds per prime):
     3 of 8 seeds give 14-stage ends; two (P = 19) have no faithful stage 15, and one (P = 17, seed 3) has a faithful
     stage 15 but no stage 16 within the search budget. **No faithful explicit end reached 16 stages**, while the faithful
     DIRK end of item 3 reached 20 [M].
   So the negative control works in the same direction as the note's (explicit general-position ends stop early, DIRK
   ends do not), but the result depends on the acceptance rule: without a faithfulness test or test (T) explicit ends
   reach 20 stages; and with my faithfulness filter one explicit end gets past stage 14 (to 15), against the note's
   "no end gets past stage 14" (with test (T), which `open.cpp` applies by default; correction 7). Small samples; the
   searches are random and budget-limited.
6. **v0 model statistics** (`v0model.py`, `logs/v0model.log`, 4000 random v0 per prime): among v0 with nodes {0,y1,y2},
   both f kill K9 in 11/1167 (P = 13), 5/1326 (17), 10/1438 (19), 2/1532 (23), 1/1602 (31); one or more in about 2/P.
   Consistent with the note's "about 1/P^2" [M, heuristic].
7. **K9 modulo small primes [X]:** 4862 = 2*11*13*17 and 19448 = 2^3*11*13*17, and 13 divides the coefficients of
   t^4..t^9. So K9 mod 17 has degree 7 and K9 mod 13 has degree 3 (t + 8t^2 + 5t^3); the note's programs reduce the
   integer coefficients directly. The K9 runs at P = 13, 17 (items 3, 4, 5, F17) therefore test a polynomial of lower
   degree. As necessary conditions for tableaux with good reduction they are valid, but statements about structure and
   frequencies at these primes concern the degenerate reduction. P = 23 keeps degree 9 and Q has no root mod 23;
   mod 19, Q has the root 11 (correction 8).

Verdict for Section 4: items 1-3 and 5 **reproduced** [M] with my own code: 20-stage general-position DIRK ends with
d_9 = 11 exist modulo 17 and 19; the v0 structure (U_6, Q_1, Q_2, T_9), the node prediction for stages 13 and 14 and a
complete faithful 20-stage end were reproduced on one sample at P = 19 (and the structure and node prediction on a
second one at P = 17). The explicit control behaves as the note says only with an extra acceptance rule (correction 7).
Item 4 (K9 searches) was not rerun; see correction 8 on K9 modulo 13 and 17. Item 6 is a heuristic count and was not
rechecked. All workstation jobs finished on their own (no job was stopped); cores 23 and 24 are free.

## Stored record DIRK methods: first row, c_1, origin rows [N]

All 29 stored DIRK tableaux in `realization/dirk/*/methods/*.txt` (orders 14-22, records and linear-only ones) have
a_11 = 0 written literally and no other entry in row 1, so c_1 = 0 and the first row is literally zero. In every file
stage 1 is the only stage with c_i = 0 (numerically, tolerance 1e-33) and the last stage is the only one with c_i = 1
(with a_nn = 0). Hence the origin-row space {u: uA = 0, uC = 0} is exactly <e_1> and the origin-column space
{x: Ax = 0, Cx = x} is exactly <e_n>: **no stored method has an origin row other than the literal zero first row**
(and none has a second origin column). This also covers the 28-stage linear tableaux of order 17 (type O, as Section A
requires for 28 < 29).

## Corrections

1. Section A, "every DIRK method of order p with the fewest stages has type O at both ends, for 12 <= p <= 16": correct;
   say that it depends on the existence of methods with 15, 18 (Zhang, [Q]), 20, 23, 26 stages, as stated. (No change
   needed beyond the existing wording.)
2. Section A, "at p = 1 trivially (backward Euler)": the statement is false at p = 1 (backward Euler is optimal and of
   type N); write "false at p = 1 as well".
3. (none for Section 1 algebra.)
4. Section 5, `dims_stored.py`/`logs/dims_stored.log`: covers 10 of the 16 stored files of orders 18-22 and omits the
   three record order-18 tableaux (`order18b/`), s36_p19_second and s43_p21_second. The claim (smallest d_9 = 12) holds
   for all 16 [N].
5. Section 2 (KK) and the table in Section 3: Q has no real root and is irreducible over Q [X], so (KK) holds at
   implicit stages too for real (or rational) tableaux; "implicit: open" can become "settled over R".
6. Section 3, node-set example: valid only as multisets in some order (e.g. left (15,16,17) = (1,0,1), right
   (16,15,14) = (0,1,0)); as written in order it is not compatible.
7. Section 4 item 1: state that the explicit control (and all searches) used test (T) of `open.cpp` (TEST=1 by
   default); without it explicit general-position ends reach 20 stages (degenerate ones), and with a faithfulness filter
   instead one explicit end reached stage 15 (none reached 16). Also say that most 20-stage DIRK ends found without
   filters are degenerate (6 of 7 here); only the faithful ones have the structure of item 2.
8. Section 4: K9 mod 17 has degree 7 and mod 13 degree 3; Q has a root mod 19 (11) and mod 31 (8, 25). K9 experiments
   should use P = 23 or larger primes where K9 keeps degree 9 and Q has no root; the statements at P = 13, 17 should
   carry this caveat.
9. Section 1 (addition, not an error): Prop. 1(c) applies to the stored 32-stage order-18 tableaux (n = dim E_9 +
   dh_8 at both ends) and holds there to 1e-83 or better, with controls; worth recording as a numerical test.

## Files and how to reproduce

Laptop, from `realization/` (each under 1 minute except the first, about 2 minutes, one core, < 0.5 GB):

    python3 checks/dirk18_30_b/stored_methods.py 100 $(ls dirk/*/methods/*.txt | sort)   >| checks/dirk18_30_b/logs/stored_methods.log
    python3 checks/dirk18_30_b/k9_stored.py 100 dirk/order17/methods/s29_p17_first.txt dirk/order18/methods/lin18_s32_a.txt dirk/order18b/methods/*.txt dirk/order2*/methods/*.txt
    cd checks/dirk18_30_b; python3 bounds_own.py; python3 k9_own.py; python3 examples_exact.py

Modular ends: `endmod.py` (builder and definitions), `structure.py` (analysis), `summarize.py`; workstation runs
described in Section 4; logs in `logs/`.
