# Check B of ChatGPT's round 8: ordinary II-beta / II-beta (order 14, 24 stages)

Checker B (independent recomputation), 2026-12-13. Claim (`cgpt/order14-24/bb/round8/README.md`, "Local results"):
the 373 contributions to the zero divisor of tau left open by round 7 (36 over k = infinity, 140 at k = 0, 104 at
k = 1, 9 at k = 2, 42 at each root of q = 6k^2 - 15k + 10) come from 22 groups of branches of the moving curve on
which the scale c has a zero or a pole.

Approach: own code only (Julia/Nemo/FLINT); no ChatGPT code run or imported (its `checks.log` was read only for the
curve digest and for comparison of the trees). Reused: our checked round-5/6/7 code for moments, the source
recurrence and tau. Labels: [X] exact computation over Q or a number field, [M] modulo primes, [N] numerical,
[P] our argument, [Q] quoted. Details and reproduction: `NOTES.md`.

## Verdicts

| Task | Verdict |
|---|---|
| Curve | **Recomputed independently and identical [X].** Our own elimination (rows 1-2 kept as polynomials in c; different extraneous factors X^58 delta^38 L25^13 L3^3 L11 L22 k^58, identified by guard resultants) and CRT over 120 primes give a primitive C(k, X) of bidegree (324, 420) whose SHA-256 in ChatGPT's file layout equals the digest in ChatGPT's log. |
| 1. Branches, orders, tau | **21 of 22 groups confirmed [X]**: same e, (vD, vT, vc), branch counts and order of tau, from our own exact Newton-Puiseux trees on C and exact Laurent series of the source point and of tau over the branch fields; the tree strings coincide with ChatGPT's. Totals confirmed: k = 2: 9; k = 1: 104; k = infinity: 36; q: 42 per root; k = 0: 76 of 140. **Not computed: the 32 branches at k = 0 over the degree-16 factor (64)**; our tree only shows that this node carries 96 = 16 x 6 sheets, consistent with 32 branches of ramification 3 [X]. Numerical cross-check [N] (independent recovery of D, c, tau at points of the branch) agrees where it ran (4 table groups: k = 2 X -> 0 e = 2, k = 1 X -> infinity, infinity X -> 1, k = 0 quadratic X/k, and about 18 other leaves; it failed or was unreliable on the rest, see `NOTES.md`). |
| 2. Totals and disjointness | 9 + 104 + 36 + 140 + 2*42 = 373 [X arithmetic]; 309 of them computed by us. Disjoint from round 7 [M + P, X]: every round-7 base support (the 13,829 layer and the two large scale-zero supports modulo 1,000,003; the exact supports over Q) avoids k = 0, 1, 2 and the roots of q, and round 7 has nothing over infinity. Within a base point the groups are distinct leaves of one tree. |
| 3. Positive-dimensional scale-zero component over the q-roots | [X] Only the 3-branch q group (12 of the 42 per root) ends on that component: X = T = k, s -> 3, beta -> 0, D -> D0 (three points of the line per root, residue field of degree 3 over Q(a)). The three 2-branch groups (30 of the 42) end at D = T = X = k with s = 10, 8, 9, beta = 6 - 2s, off the line. All four have X = k, which round-7 check B's saturation by X - k removed; this is why round 7 did not see them (`NOTES.md` Section 5). |

No error found in the parts checked.

## Additional findings

- Over the same base points, every other branch we computed on which c has a zero or a pole has tau of order <= 0
  (for example eight branches at k = 1 with vc = 1, vtau = 0, which the README mentions, and six c-pole leaves over
  X = 4 at k = 2). Nodes with residue fields of degree > 8 or > 12 were not expanded; we make no completeness claim.
- The det H orders of our kernel basis equal ChatGPT's h column at q (16, 17, 15, 16) but differ elsewhere (basis
  dependent, as stated in the README).

## Not checked

- The 64 contributions of the degree-16 group at k = 0 (ChatGPT's separate origin computation) [Q].
- ChatGPT's coefficient-bound proof for the curve (our curve's correctness rests on the digest agreement of two
  independent computations, and on our own bound given exact division, checked modulo primes only).
- The pencil / upper-bound material (`pencil.md`), not part of this task.

Recommendation: commit this folder (`CHECK.md`, `NOTES.md`, `code/`, `logs/`). The data files (curve, 120 residue
files) stay on the workstation; the curve is reproduced in about 10 core-minutes.
