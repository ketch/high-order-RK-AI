# Check: order of u (υ) at the IIβ Newton records zeroX12 and inf4, second exact computation

*Added 2026-12-15 by the supervisor: the inf4 run at precision 160 has finished (`logs/inf.log`, now complete): u = -54, Hensel condition true, D* = D + O(v^130), u(D*) to absprec 64, the same leading coefficient as at precision 80; wall time 6 h 16 min for the whole inf job, peak resident memory 9.8 GB.*

2026-12-14, for `writeup/order14/sections/sec7_iib.tex`, lemma `lem:iib-special`, table `tab:iib-special`. Method,
notation and reproduction: `NOTES.md`. Labels: [X] exact computation, [P] our argument, [Q] quoted.
Code: round10_b's team code (`realization/checks/cgpt_o14_round10_b/code/`) with a small patch (`code/branch10u.jl`,
`code/branch10u.diff`); not newton19's code (not read).

## 1. Results

| record | leaf (round10_b notation) | places, e | other orders X E3 n6 D . T c s beta delta; v(h); v(tau) | v(u) | status |
|---|---|---|---|---:|---|
| zeroX12 | `1/1d1m42 2/3d2m1` | 2, e = 3 | 0 9 11 3 . 2 -2 0 0 3; 10; 2 | **12** | [X], certified at precisions 80 and 160 |
| inf4 | `1/1d1m78 1/1d6m6 1/6d6m1` | 6, e = 6 | -6 -60 -42 0 . 0 1 0 0 -12; -213; 2 | **-54** | [X], certified at precision 80 (160 still running) |

Certificate data (`logs/zeroX.log`, `logs/inf.log`, lines `UCERT` and `UDETAIL`):

| record | precision | Hensel data v(g0) >=, v(g1), v(g2) >=, v(g3) >= | D* = D + O(v^d0) | u(D*): order, absprec | leading coefficient |
|---|---:|---|---:|---|---|
| zeroX12 | 80 | 86, 17, 15, 15 (condition holds) | 69 | 12, 69 | -699215...1767 / 963092...7600 (rational), nonzero |
| zeroX12 | 160 | 161, 17, 15, 15 (holds) | 144 | 12, 144 | the same rational number |
| inf4 | 80 | -40, -90, -90, -84 (holds) | 50 | -54, -16 | a nonzero element of the degree-6 leaf field |

In every row the order and leading coefficient of u(D*) equal those of u(D) at the same precision, and t - T u,
sg - s u, bb - beta u vanish to their absprec (zeroX12: 74/72/72 at 80, 149/147/147 at 160; inf4: -16/-16/-16 at
80), which checks the u series against T, s, beta from the separate solve_Tsb.

Comparison (made after the values above were final): ChatGPT's 12 and -54 per place [Q:
`cgpt/order14-24/bb/round10/checks.log` lines 74, 135] and o14_iib_newton19's 12 and -54 [Q: its `CHECK.md` table rows
zeroX12 and inf4]: **both agree**. With this, the u entries of zeroX12 and inf4 have two exact team computations
(FINDINGS 262 and this check).

## 2. Is the precision-80 run a certificate for inf4 on its own?

Yes [X, P]. The chain is: exact tree and exact leaf series (round10_b's code, unchanged); tracked-precision Laurent
arithmetic (`ps.jl`); the Newton-polygon (Hensel) bound, which shows that the true root of the node cubic is
D* = D + O(v^50); evaluation of the polynomial u(k, X, D) at D truncated to O(v^50), which gives u(k, X, D*) modulo
v^-16. Its coefficient at v^-54 is a nonzero element of the leaf field (an exact zero test), and all coefficients below
v^-54 are exactly zero, so v(u) = -54 at each of the 6 conjugate places, with 38 orders of margin between the leading
term and the precision limit. No step uses a precision guess or a numerical value.

The precision-160 run would add a repeat with all truncations moved (relative precision doubled, a different absprec
for D, k, X): agreement of the order and the leading coefficient would guard against an error in the precision
bookkeeping itself (for example a wrong absprec rule in `ps.jl`). It is a consistency check, not a needed step. The
same repeat was done for zeroX12 and both controls, and agreed in every case (Section 4).

The one input the certificate takes from round10_b's code without a new check is the choice of the root: D* is the
root of the cubic selected by round10_b's `branch_source` (the only one with a common root c of both scale equations;
exactly one source solution was found at each precision). The same selection gives the other entries of these records
(D, T, c, s, beta, v(h), v(tau)), which agree with ChatGPT's and newton19's values.

## 3. The inf4 path: `1/6d6m1` (ours) and `1/6d1m1` (newton19) are the same record

The two codes count the degree differently. In round10_b's `puiseux.jl` the edge string is built as
`"$n/$(e)d$(degree(L2))m$(mu)"`, where L2 is the field after adjoining the edge root, so d is the **absolute** degree of
the field over Q. newton19's `CHECK.md` says that its d is the degree of the edge factor **over the current field**
(relative degree). In inf4 the second step `1/1d6m6` adjoins a root of degree 6 (multiplicity 6). The third step, slope
1/6, has its root already in that field: relative degree 1 (newton19's `d1`), absolute degree still 6 (our `d6`). At the
other records the two notations agree because there the last step adds no field degree, or the earlier steps are
over Q (e.g. zeroX12 `1/1d1m42 2/3d2m1` in both). ChatGPT's own label for this record, `-1/1d1m78(3/2) 1/1d6m6 1/6d6m1`
(checks.log line 135), uses the absolute degree as we do.

The place data match: the first two steps are the same (`1/1d1m78`, `1/1d6m6`), there is one leaf below them, with
e = 6 and a degree-6 field (6 places, 36 sheets), and the other orders -6 -60 -42 0 . 0 1 0 0 -12, v(h) = -213,
v(tau) = 2 are the same in round10_b, newton19 and ChatGPT. Also, in round10_b's tree at k = infinity (reproduced here
identically) the node `1/1d1m78 1/1d6m6` has exactly this one child leaf, so the record cannot be another branch.

## 4. Controls

- Trees [X]: the complete Newton-Puiseux trees at zeroX (132 sheets, 13 leaves) and at k = infinity, X = infinity
  (133 sheets, 6 leaves, 2 pruned edges) are identical, line by line (edges, precisions, leaves, sheet counts), to
  round10_b's `logs/branch/zeroX.log` and `logs/branch/inf.log`.
- Reproduction of round10_b's lines [X]: at the lowest precision our run gives round10_b's results exactly: zeroX12 at
  precision 20: `0 9 11 3 >=12 2 -2 0 0 3`, v(h) 10, v(tau) 2; inf4 at 40: `-6 -60 -42 0 >=-56 0 1 0 0 -12`, v(h) -213,
  v(tau) 2; zeroX13 fails at 20 with the same error as in round10_b. At the higher precisions all entries other than
  u stay the same.
- u at control leaves of the same bases, where round10_b had u exactly [X]: zeroX13 (`1/1d1m42 3/5d1m1`) u = 20 at
  precisions 80 and 160 (Hensel holds, D* = D + O(v^60), O(v^138); u(D*) to absprec 60, 138; the same leading
  coefficient); inf1 (`2/3d1m1`) u = -31 at precisions 40, 80 and 160 (Hensel holds; u(D*) to absprec -3, 37, 117;
  the same leading coefficient 439804651110400/5559060566555523). Both equal round10_b's values.

## 5. Cost

| run | wall time | peak resident memory |
|---|---|---|
| zeroX (tree + zeroX13 at 20/80/160 + zeroX12 at 20/80/160) | 1 h 13 min | 7.4 GB |
| inf (tree + inf1 at 40/80/160 + inf4 at 40/80) | about 1 h 13 min to the end of inf4 at 80 | 7.3 GB so far |
| inf4 at precision 160 | still running when written | |

Single-threaded, memory cap 32 GB (not reached).

## Files

`NOTES.md`, `CHECK.md`, `code/branch10u.jl`, `code/branch10u.diff`, `code/launch.sh`, `logs/zeroX.log`, `logs/inf.log`
(snapshot; the precision-160 stage of inf4 is to be appended when it finishes).
