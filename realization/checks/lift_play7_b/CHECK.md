# Check B of the exact distinct-node plays in `realization/lift_play7/`

Date: 2026-12-11. Independent checker B (one AI agent). Not peer reviewed.
Labels: [P] proved, [X] exact computation, [M] modulo a prime, [N] numerical.

**Verdict: holds.** Every claim listed in the brief was reproduced in exact arithmetic by my own code, written from the
definition of the game before I looked at any of the author's programs (I read only the JSON format and the author's
`NOTES.md`; I did not read `gengine.py`, `verify_frac.py`, `verify_quad.py` or any other author code, before or after).

## What was checked

The game (from `realization/growth_measure/NOTES.md`, Section 1, and the brief): P_j = polynomials of degree <= j,
J = integration from 0, t = multiplication by t; initially U_j = P_j for j = 0..k. A move is (x, H, nu), nu a functional on
P_H that kills W_x(H) = J U_(H-1) + (t - x) U_(H-1) and does not kill U_H; then U_j <- U_j cap ker(nu|P_j) for j <= H. All
nodes distinct. d_j = number of moves with H < j. Goal: U_k = 0.
Functionals are read as nu(t^i) = nu[i] (the format of the author's files).

`verify_game.py FILE KEY [--frac]` checks, for every move: the node differs from all earlier nodes (as an element of the
field); nu(t^i) = 0 for i > H; nu kills a spanning set of W_x(H); nu does not vanish on U_H; and W_x(H) is contained in U_H
(sanity check of the invariant). It then updates the U_j (exact reduced row echelon bases), and at the end checks U_k = 0 and
computes d. For each move it also reports dim W_x(H) at the node and its rank at 4 random rational y. Arithmetic: python-flint
`fmpq`, or `fractions.Fraction` (`--frac`) for a second run over Q; over the quadratic field, elements c0 + c1 a with the
multiplication and inverse written out by hand (a^2 = s + r a from the field polynomial; inverse via the conjugate).

Generic value of dim W_y(H) (over the field of rational functions in y): the rank at any particular y is a lower bound,
and dim U_H is an upper bound, because W_y(H) is contained in U_H for every y [P: J U_(j-1), t U_(j-1) and U_(j-1) lie in
U_j initially, and every move preserves this, since nu kills J U_(H-1) and (t - x) U_(H-1) and, on U_(H-1), also x U_(H-1)].
So when the rank at a random y equals dim U_H, the generic value is exactly dim U_H and the generic slack
dim U_H - dim W_y(H) is exactly 0 [X]; a node is then special if dim W_x(H) < dim U_H at that node [X].

Negative tests (`negative_tests.py`, `logs/neg.log`): seven corrupted copies of the k = 7 play (perturbed functional at
stage 10, other nodes at stages 10 and 12, a repeated node, last stage dropped, order lowered, a functional that kills U_H)
are all rejected, each for the expected reason.

All runs on the workstation (`~/rk_chk_lift_b`), cores 48 and 49, one single-threaded process per core, memory cap 4-8 GB
(peak resident 40 MB; the k = 10 run took 26 s, all others under 2 s). The input files on the workstation have the same MD5
as the repository copies (`play_best.json` acbfaa64..., `play10_s3.json` 28e43e19...).

## Results

1. **k = 7 play (`play_best.json`, key `k7`) [X]**: 18 moves, all valid; nodes rational and distinct; U_7 = 0;
   orders 7,1,2,3,3,4,4,5,5,6,6,7,7,7,7,7,7,7, so d = (d_0, ..., d_7) = (0, 0, 1, 2, 4, 6, 8, 10). Same result with
   `fmpq` and with `Fraction` (`logs/k7_flint.log`, `logs/k7_frac.log`, identical). The cut intervals agree with the
   author's pattern (Section 2 of the author's NOTES).
2. **k = 8 play (key `k8`) [X]**: 22 moves, all valid; nodes rational and distinct; U_8 = 0;
   d = (0, 0, 1, 2, 4, 6, 8, 10, 13), so d_8 = 13 (`logs/k8_flint.log`, `logs/k8_frac.log`, identical). Cut intervals
   agree with the author's pattern.
3. **k = 10 and k = 9 plays (`play10_s3.json`, keys `k10`, `k9`) [X]**:
   - Field: g = g0 + g1 a + a^2 with discriminant g1^2 - 4 g0 g2 > 0 and not the square of a rational (numerator and
     denominator in lowest terms are not both perfect squares). So g is irreducible over Q, K = Q(a) is a real quadratic
     field, and every element of K, in particular every node, is real under either real embedding.
   - k = 10: 31 moves, all valid over K; nodes distinct in K (hence distinct reals under either embedding); U_10 = 0;
     d = (0, 0, 1, 2, 4, 6, 8, 10, 13, 16, 20) (`logs/k10_flint.log`). Nodes of stages 19 (the node is a itself) and 21
     are irrational; all others are rational.
   - k = 9: 26 moves, all valid over K; U_9 = 0; d = (0, 0, 1, 2, 4, 6, 8, 10, 13, 16) (`logs/k9_flint.log`).
     Relation to the k = 10 play (`compare_k9_k10.py`, `logs/compare_k9_k10.log`): the k = 9 play is stages 1-26 of the
     k = 10 play, with the order-10 stages (1, 21, 23-26) given order 9 and their functionals restricted to P_9; stages
     27-31 (which cut only level 10) are dropped. I checked the k = 9 play on its own, not through this relation.
   - Special stages (dim W_x(H) < generic value, generic slack exactly 0, slack 1 at the node): 10, 12, 14, 17, 19, 21 in
     the k = 10 play, as the author states; in the k = 9 play stages 10, 12, 14, 17, 19 (stage 21 has order 9 there and is
     not special).
4. **Special nodes at stages 10 and 12 of the k = 7 play [X]**: stage 10 (x = 3, H = 6): dim U_6 = 6, dim W_3(6) = 5,
   rank of W_y(6) at random y = 6, so the generic value is 6 and the generic slack is 0, while the slack at the node is 1.
   Stage 12 (x = -4121580/94371593, H = 7): dim U_7 = 7, dim W_x(7) = 6, generic value 7, generic slack 0, slack 1.
   So no move of order 6 (resp. 7) exists at a generic node at these states, and these two stages require their special
   nodes. The same holds in the k = 8 play.
   Remark: by this definition stage 1 (node 0, nu = evaluation at 0) is also special in every play (dim W_0(k) = k
   against the generic value k + 1); the author's lists do not mention it, which is harmless.

## What is proved

[X] These four plays are valid plays of the distinct-node one-end game as defined above: over Q for k = 7 and 8, and over
the real quadratic field K for k = 9 and 10 (hence over R). Therefore, in that game, with distinct real nodes:

- the least d_7 over plays reaching U_7 = 0 is at most 10, and in fact the whole sequence (0, 0, 1, 2, 4, 6, 8, 10) is
  attained by one play;
- the least d_8 (for k = 8) is at most 13;
- the least d_9 (for k = 9) is at most 16, and the least d_10 (for k = 10) is at most 20.

These are upper bounds only. Nothing here addresses lower bounds in the game, optimality of these plays, or whether the
plays are ends of tableaux of a given order. The passage from a game play to a system (A, C, eta) admissible at k is
Lemma A (iii) of `growth_measure/NOTES.md`, which I did not recheck.

## Problems found

None in the claims. One minor remark: stage 1 is special too (see item 4), which the author's lists omit.

## Files (all in `realization/checks/lift_play7_b/`)

| file | purpose |
|---|---|
| `verify_game.py` | the independent exact verifier (over Q with fmpq or Fraction; over Q(a)) |
| `negative_tests.py` | corrupted copies of the k = 7 play must fail |
| `compare_k9_k10.py` | how the k = 9 play is derived from the k = 10 play |
| `logs/k7_flint.log`, `logs/k7_frac.log`, `logs/k8_flint.log`, `logs/k8_frac.log` | k = 7, 8 runs (two arithmetics) |
| `logs/k10_flint.log`, `logs/k9_flint.log` | k = 10, 9 runs over K |
| `logs/neg.log`, `logs/compare_k9_k10.log` | negative tests; k9/k10 relation |

The k = 7, 8 logs and the negative tests were produced by `verify_game.py` before the line
`sys.set_int_max_str_digits(0)` was added (needed only to parse the thousands-of-digit integers of `play10_s3.json`);
the k = 9, 10 logs by the current file.
